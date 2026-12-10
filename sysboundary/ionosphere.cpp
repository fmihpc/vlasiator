/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2017-2026 University of Helsinki
 * Copyright 2024-2025 CSC - IT Center for Science
 *
 * For details of usage, see the COPYING file and read the "Rules of the Road"
 * at https://www.helsinki.fi/en/researchgroups/vlasiator
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/*!\file ionosphere.cpp
 * \brief Implementation of the class SysBoundaryCondition::Ionosphere to handle cells classified as
 * sysboundarytype::IONOSPHERE.
 */

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <filesystem>
#include <iomanip>
#include <fstream>
#include <sstream>

#ifdef IONOSPHERE_EXTERNAL_COUPLING
#include <hdf5.h>
#endif /* IONOSPHERE_EXTERNAL_COUPLING */

#include "ionosphere.h"
#include "../projects/project.h"
#include "../projects/Magnetosphere/Magnetosphere.h"
#include "../projects/projects_common.h"
#include "../vlasovsolver/vlasovmover.h"
#include "../fieldsolver/fs_common.h"
#include "../fieldsolver/ldz_magnetic_field.hpp"
#include "../fieldtracing/fieldtracing.h"
#include "../common.h"
#include "../object_wrapper.h"

#include <Eigen/Dense>
#include <unsupported/Eigen/SparseExtra>
#include "../fieldtracing/fieldtracing.h"
#include "ionosphere_tables.h"

#define Vec3d Eigen::Vector3d
#define cross_product(av, bv) (av).cross(bv)
#define dot_product(av, bv) (av).dot(bv)
#define vector_length(v) (v).norm()
#define normalize_vector(v) (v).normalized()

#ifdef DEBUG_VLASIATOR
#ifndef DEBUG_IONOSPHERE
#define DEBUG_IONOSPHERE
#endif
#endif
#ifdef DEBUG_SYSBOUNDARY
#ifndef DEBUG_IONOSPHERE
#define DEBUG_IONOSPHERE
#endif
#endif

namespace SBC {
   IonosphereBoundaryVDFmode boundaryVDFmode = FixedMoments;

   SphericalTriGrid ionosphereGrid; /*!< Ionosphere finite element grid */

   std::vector<IonosphereSpeciesParameters> Ionosphere::speciesParams;
   std::vector<IonosphereSpeciesParameters*> Ionosphere::speciesParamsRead;

   // Static ionosphere member variables
   Real Ionosphere::innerRadius;
   Real Ionosphere::radius;
   string Ionosphere::downmapSamplingModeStr;
   Real Ionosphere::recombAlpha;                /*!< Recombination parameter, determining atmosphere ionizability (parameter) */
   Real Ionosphere::F10_7;                      /*!< Solar 10.7 Flux value (parameter) */
   Real Ionosphere::downmapRadius;              /*!< Radius from which FACs are downmapped (RE) */
   Real Ionosphere::downmapSamplingWidth;       /*!< Stencil width for FACs downmapping routines */
   enum Ionosphere::downmapSamplingMode Ionosphere::downmapFACsamplingMode = Ionosphere::Pointwise; /*!< FAC downmap mode flag */

   Real Ionosphere::unmappedNodeRho;            /*!< Electron density of ionosphere nodes that don't couple to the magnetosphere */
   Real Ionosphere::unmappedNodeTe;             /*!< Electron temperature of ionosphere nodes that don't couple to the magnetosphere */
   Real Ionosphere::ridleyParallelConductivity; /*!< Constant parallel conductivity in the Ridley conductivity model */
   Real Ionosphere::couplingTimescale;          /*!< Magnetosphere->Ionosphere coupling timescale (seconds) */
   Real Ionosphere::couplingInterval;           /*!< Ionosphere update interval */
   int  Ionosphere::solveCount;                 /*!< Counter of the number of solvings */
   Real Ionosphere::backgroundIonisation;       /*!< Background ionisation due to stellar UV and cosmic rays */
   bool Ionosphere::useEigenSolver;
   int  Ionosphere::solverMaxIterations;
   Real Ionosphere::solverRelativeL2ConvergenceThreshold;
   int  Ionosphere::solverMaxFailureCount;
   Real Ionosphere::solverMaxErrorGrowthFactor;
   bool Ionosphere::solverPreconditioning;
   bool Ionosphere::solverUseMinimumResidualVariant;
   bool Ionosphere::solverToggleMinimumResidualVariant;
   Real Ionosphere::shieldingLatitude;
   enum Ionosphere::IonosphereConductivityModel Ionosphere::conductivityModel;
   string Ionosphere::externalITFile;
   Real Ionosphere::fixedSigmaH;
   Real Ionosphere::fixedSigmaP;

   // Offset field aligned currents so their sum is 0
   void SphericalTriGrid::offset_FAC() {

      if (nodes.size() == 0) {
         return;
      }

      // Separately make sure that both hemispheres are divergence-free
      Real northSum = 0.;
      int northNum = 0;
      Real southSum = 0.;
      int southNum = 0;

      for (uint n = 0; n < nodes.size(); n++) {
         if (nodes[n].x[2] > 0) {
            northSum += nodes[n].parameters[ionosphereParameters::SOURCE];
            northNum++;
         } else {
            southSum += nodes[n].parameters[ionosphereParameters::SOURCE];
            southNum++;
         }
      }

      northSum /= northNum;
      southSum /= southNum;

      for (uint n = 0; n < nodes.size(); n++) {
         if (nodes[n].x[2] > 0) {
            nodes[n].parameters[ionosphereParameters::SOURCE] -= northSum;
         } else {
            nodes[n].parameters[ionosphereParameters::SOURCE] -= southSum;
         }
      }
   }

   // Scale all nodes' coordinates so that they are situated on a spherical
   // shell with radius R
   void SphericalTriGrid::normalizeRadius(Node& n, Real R) {
      Real L = sqrt(n.x[0] * n.x[0] + n.x[1] * n.x[1] + n.x[2] * n.x[2]);
      for (int c = 0; c < 3; c++) {
         n.x[c] *= R / L;
      }
   }

   // Regenerate linking information between nodes and elements
   // Note: if this runs *before* stitchRefinementInterfaces(), there will be no
   // more information about t-junctions, so further stitiching won't work
   void SphericalTriGrid::updateConnectivity() {

      for (uint n = 0; n < nodes.size(); n++) {
         nodes[n].numTouchingElements = 0;

         for (uint e = 0; e < elements.size(); e++) {
            for (int c = 0; c < 3; c++) {
               if (elements[e].corners[c] == n) {
                  nodes[n].touchingElements[nodes[n].numTouchingElements++] = e;
               }
            }
         }
      }
   }

   // Initialize base grid as a tetrahedron
   void SphericalTriGrid::initializeTetrahedron() {
      // clang-format off
      const static std::array<uint32_t, 3> seedElements[4] = {
         {1,2,3}, {1,3,4}, {1,4,2}, {2,4,3}
      };
      const static std::array<Real, 3> nodeCoords[4] = {
         { 0.,      0.,       1.73205},
         { 0.,      1.63299, -0.57735},
         {-1.41421,-0.816497,-0.57735},
         { 1.41421,-0.816497,-0.57735}
      };
      // clang-format on

      // Create nodes
      // Additional nodes from table
      for (const auto& coords : nodeCoords) {
         Node newNode;
         newNode.x = coords;
         normalizeRadius(newNode, Ionosphere::innerRadius);
         nodes.push_back(newNode);
      }

      // Create elements
      for (const auto& seed : seedElements) {
         Element newElement;
         newElement.corners = seed;
         elements.push_back(newElement);
      }

      // Link elements to nodes
      updateConnectivity();
   }

   // Initialize base grid as an Octahedron
   void SphericalTriGrid::initializeOctahedron() {
      // clang-format off
      const static std::array<uint32_t, 3> seedElements[8] = {
         {0,1,2}, {0,2,3}, {0,3,4}, {0,4,1},
         {5,2,1}, {5,3,2}, {5,4,3}, {5,1,4},
      };
      const static std::array<Real, 3> nodeCoords[6] = {
         { 0, 0, 1},
         { 1, 0, 0},
         { 0, 1, 0},
         {-1, 0, 0},
         { 0,-1, 0},
         { 0, 0,-1}
      };
      // clang-format on

      // Create nodes
      // Additional nodes from table
      for (const auto& coords : nodeCoords) {
         Node newNode;
         newNode.x = coords;
         normalizeRadius(newNode, Ionosphere::innerRadius);
         nodes.push_back(newNode);
      }

      // Create elements
      for (const auto& seed : seedElements) {
         Element newElement;
         newElement.corners = seed;
         elements.push_back(newElement);
      }

      // Link elements to nodes
      updateConnectivity();
   }

   // Initialize base grid as a icosahedron
   void SphericalTriGrid::initializeIcosahedron() {
      // clang-format off
      const static std::array<uint32_t, 3> seedElements[20] = {
        { 0, 2, 1}, { 0, 3, 2}, { 0, 4, 3}, { 0, 5, 4},
        { 0, 1, 5}, { 1, 2, 6}, { 2, 3, 7}, { 3, 4, 8},
        { 4, 5, 9}, { 5, 1,10}, { 6, 2, 7}, { 7, 3, 8},
        { 8, 4, 9}, { 9, 5,10}, {10, 1, 6}, { 6, 7,11},
        { 7, 8,11}, { 8, 9,11}, { 9,10,11}, {10, 6,11}
      };
      const static std::array<Real, 3> nodeCoords[12] = {
        { 0.,       0.,       1.17557},  { 1.05146,  0.,       0.525731},
        { 0.32492,  1.0,      0.525731}, {-0.850651, 0.618034, 0.525731},
        {-0.850651,-0.618034, 0.525731}, { 0.32492, -1.0,      0.525731},
        { 0.850651, 0.618034,-0.525731}, {-0.32492,  1.0,     -0.525731},
        {-1.051460, 0.      ,-0.525731}, {-0.32492, -1.0,     -0.525731},
        { 0.850651,-0.618034,-0.525731}, { 0.     ,  0.,      -1.17557}
      };
      // clang-format on

      // Create nodes
      // Additional nodes from table
      for (const auto& coords : nodeCoords) {
         Node newNode;
         newNode.x = coords;
         normalizeRadius(newNode, Ionosphere::innerRadius);
         nodes.push_back(newNode);
      }

      // Create elements
      for (const auto& seed : seedElements) {
         Element newElement;
         newElement.corners = seed;
         elements.push_back(newElement);
      }

      // Link elements to nodes
      updateConnectivity();
   }

   // Spherical fibonacci base grid with arbitrary number of nodes n>8,
   // after Keinert et al 2015
   void SphericalTriGrid::initializeSphericalFibonacci(int n) {

      phiprof::Timer timer{"ionosphere-sphericalFibonacci"};
      // Golden ratio
      const Real Phi = (sqrt(5) + 1.) / 2.;

      auto madfrac = [](Real a, Real b) -> float { return a * b - floor(a * b); };

      // Forward spherical fibonacci mapping with n points
      auto SF = [madfrac, Phi](int i, int n) -> Vec3d {
         Real phi = 2 * M_PI * madfrac(i, Phi - 1.);
         Real z = 1. - (2. * i + 1.) / n;
         Real sinTheta = sqrt(1 - z * z);
         return {cos(phi) * sinTheta, sin(phi) * sinTheta, z};
      };

      // Sample delaunay triangulation of the spherical fibonaccy grid around the given
      // point and return adjacent vertices
      auto SFDelaunayAdjacency = [SF, Phi](int j, int n) -> std::vector<int> {
         Real cosTheta = 1. - (2. * j + 1.) / n;
         Real z = max(0., round(0.5 * log(n * M_PI * sqrt(5) * (1. - cosTheta * cosTheta)) / log(Phi)));

         Vec3d nearestSample = SF(j, n);
         std::vector<int> nearestSamples;

         // Sample neighbourhood to find closest neighbours
         // Magic rainbow indexing
         for (int i = 0; i < 12; i++) {
            int r = i - floor(i / 6) * 6;
            int c = 5 - abs(5 - r * 2) + floor((int)r / 3);
            int k = j + (i < 6 ? +1 : -1) * (int)round(pow(Phi, z + c - 2) / sqrt(5.));

            Vec3d currentSample = SF(k, n);
            Vec3d nearestToCurrentSample = currentSample - nearestSample;
            Real squaredDistance = dot_product(nearestToCurrentSample, nearestToCurrentSample);

            // Early reject by invalid index and distance
            if (k < 0 || k >= n || squaredDistance > 5. * 4. * M_PI / (sqrt(5) * n)) {
               continue;
            }

            nearestSamples.push_back(k);
         }

         // Make it delaunay
         std::vector<int> adjacentVertices;
         for (int i = 0; i < (int)nearestSamples.size(); i++) {
            int k = nearestSamples[i];
            int kPrevious = nearestSamples[(i + nearestSamples.size() - 1) % nearestSamples.size()];
            int kNext = nearestSamples[(i + 1) % nearestSamples.size()];

            Vec3d currentSample = SF(k, n);
            Vec3d previousSample = SF(kPrevious, n);
            Vec3d nextSample = SF(kNext, n);

            if (dot_product(previousSample - nextSample, previousSample - nextSample) > dot_product(currentSample - nearestSample, currentSample - nearestSample)) {
               adjacentVertices.push_back(nearestSamples[i]);
            }
         }

         // Special case for the pole
         if (j == 0) {
            adjacentVertices.pop_back();
         }

         return adjacentVertices;
      };

      // Create nodes
      for (int i = 0; i < n; i++) {
         Node newNode;

         Vec3d pos = SF(i, n);
         newNode.x = {pos[0], pos[1], pos[2]};
         normalizeRadius(newNode, Ionosphere::innerRadius);

         nodes.push_back(newNode);
      }

      // Create elements
      for (int i = 0; i < n; i++) {
         std::vector<int> neighbours = SFDelaunayAdjacency(i, n);

         // Build a triangle fan around the neighbourhood
         for (uint j = 0; j < neighbours.size(); j++) {
            if (neighbours[j] > i && neighbours[(j + 1) % neighbours.size()] > i) {
               // Only triangles in "positive" direction to avoid double cover.
               Element newElement;
               newElement.corners = {(uint)i, (uint)neighbours[j], (uint)neighbours[(j + 1) % neighbours.size()]};
               elements.push_back(newElement);
            }
         }
      }

      updateConnectivity();
   }

   // Read an arbitrary ionosphere grid, in either Wavefront OBJ
   // or VTK ASCII format.
   // The file should contain only a single triangle grid (and be otherwise
   // reasonable for use as an ionosphere mesh)
   void SphericalTriGrid::initializeGridFromFile(string pathString) {
      filesystem::path path = pathString;
      ifstream fi;
      fi.open(pathString.c_str());
      if (!fi.is_open()) {
         cerr << "(IONOSPHERE) Could not open file: " << pathString << endl;
         abort();
      }
      string line;
      if (path.extension() == ".obj") {
         while (getline(fi, line)) {
            // Ignore all data other than vertices and faces
            if (!(line.rfind("v\t", 0) == 0 || line.rfind("v ", 0) == 0 || line.rfind("f", 0) == 0)) {
               continue;
            }

            // Read vertices
            while (line.rfind("v ", 0) == 0) {
               istringstream ss(line.substr(1));
               double num1, num2, num3;
               if (!(ss >> num1 >> num2 >> num3)) {
                  cerr << "(IONOSPHERE) Error reading vertex information of line \"" << line << "\" in " << pathString << endl;
                  abort();
               }
               Node newNode;
               newNode.x = {num1, num2, num3};
               normalizeRadius(newNode, Ionosphere::innerRadius);
               nodes.push_back(newNode);
               getline(fi, line);
            }

            int length = nodes.size();
            // Read faces, support negative number specification
            while (line.rfind("f", 0) == 0) {
               istringstream ss(line.substr(1));
               string faceArg;
               std::vector<int> vertexIndices;
               // Ignore normal and texture vertices
               while (ss >> faceArg) {
                  istringstream fss(faceArg);
                  int v;
                  if (!(fss >> v)) {
                     cerr << "(IONOSPHERE) Error reading face information of line \"" << line << "\" in " << pathString << endl;
                     abort();
                  }
                  // Support negative indices (indices are 1-indexed)
                  if (v < 0) {
                     v = length + v;
                  } else {
                     v = v - 1;
                  }
                  if (v < 0 || v >= length) {
                     cerr << "(IONOSPHERE) Invalid vertex index (" << v << ") specified in \"" << line << "\" in " << pathString << endl;
                     abort();
                  }
                  vertexIndices.push_back(v);
               }
               if (vertexIndices.size() != 3) {
                  cerr << "(IONOSPHERE) Too many vertex indices (" << vertexIndices.size() << ") specified in \"" << line << "\" in " << pathString << " (Only triangulated meshes are supported)" << endl;
                  abort();
               }
               Element newElement;
               newElement.corners = std::array<uint32_t, 3>{(uint32_t)vertexIndices[0], (uint32_t)vertexIndices[1], (uint32_t)vertexIndices[2]};
               elements.push_back(newElement);
               getline(fi, line);
            }
         }

         if (nodes.size() == 0) {
            cerr << "(IONOSPHERE) Error reading nodes in \"" << pathString << "\", expected a non-zero number of nodes to be specified." << endl;
            abort();
         }

         if (elements.size() == 0) {
            cerr << "(IONOSPHERE) Error reading faces in \"" << pathString << "\", expected a non-zero number of faces to be specified." << endl;
            abort();
         }
      } else if (path.extension() == ".vtk") {
         if (!getline(fi, line)) {
            cerr << "(IONOSPHERE) Error reading version string in " << pathString << endl;
            abort();
         }
         if (!(line.rfind("# vtk DataFile Version ", 0) == 0)) {
            cerr << "(IONOSPHERE) Expected mandatory VTK version string, obtained \"" << line << "\" in " << pathString << endl;
            abort();
         }
         float version = stof(line.substr(23));
         if (version > 4.2) {
            cerr << "(IONOSPHERE) VTK version unsupported, expected legacy version less than 4.2, instead obtained " << version << " in " << pathString << endl;
            abort();
         }
         if (!getline(fi, line)) {
            cerr << "(IONOSPHERE) Error reading mandatory description string in " << pathString << endl;
            abort();
         }
         if (!getline(fi, line)) {
            cerr << "(IONOSPHERE) Error reading mandatory data type string in " << pathString << ", ASCII or BINARY data not specified." << endl;
            abort();
         }
         if (line != "ASCII") {
            cerr << "(IONOSPHERE) Only ASCII VTK data is supported, obtained " << line << endl;
            abort();
         }

         if (getline(fi, line)) {
            stringstream ss(line);
            string dataset;
            string data;
            if (ss >> dataset >> data) {
               if (dataset != "DATASET" || data != "UNSTRUCTURED_GRID") {
                  cerr << "(IONOSPHERE) Could not find DATASET specification in " << pathString << endl;
                  abort();
               }
            }
         } else {
            cerr << "(IONOSPHERE) Error reading mandatory DATASET string in " << pathString << endl;
            abort();
         }

         if (getline(fi, line)) {
            std::vector<Real> coords;
            stringstream pss(line);
            string points;
            unsigned int size;
            string type;

            if (!(pss >> points >> size >> type)) {
               cerr << "(IONOSPHERE) Could not read POINTS field \"" << line << "\"" << " in " << pathString << endl;
               abort();
            }

            if (!(points == "POINTS")) {
               cerr << "(IONOSPHERE) Mandatory POINTS field not found, obtained " << line << "\" in " << pathString << endl;
               abort();
            }

            if (type != "float" && type != "double") {
               cerr << "(IONOSPHERE) Only float or double are supported, obtained \"" << type << "\" in " << pathString << endl;
               abort();
            }

            while (getline(fi, line) && all_of(line.begin(), line.end(), [](char c) { return c == 'e' || c == 'E' || c == '+' || c == '.' || c == ' ' || c == '-' || isdigit(c); })) {
               stringstream css(line);
               double x;
               while (css >> x) {
                  coords.push_back(x);
               }
            }

            if (coords.size() != size * 3) {
               cerr << "(IONOSPHERE) Number of coordinates in POINTS field (" << size * 3 << ") does not match number of coordinates found (" << coords.size() << ") in " << pathString << endl;
               abort();
            }

            for (unsigned int i = 0; i < coords.size(); i += 3) {
               Node newNode;
               newNode.x = {coords[i], coords[i + 1], coords[i + 2]};
               normalizeRadius(newNode, Ionosphere::innerRadius);
               nodes.push_back(newNode);
            }

         } else {
            cerr << "(IONOSPHERE) Could not read POINTS field in " << pathString << endl;
            abort();
         }

         if (!fi.eof()) {
            stringstream css(line);
            string cells;
            unsigned int cellNum;
            unsigned int size;

            if (!(css >> cells >> cellNum >> size)) {
               cerr << "(IONOSPHERE) Could not read CELLS field \"" << line << "\"" << " in " << pathString << endl;
               abort();
            }

            if (!(cells == "CELLS")) {
               cerr << "(IONOSPHERE) Mandatory CELLS field not found, obtained " << line << "\" in " << pathString << endl;
               abort();
            }

            if (!(cellNum * 4 == size)) {
               cerr << "(IONOSPHERE) Incorrect number of entries for the corresponding number of cells, obtained " << line << "\" in " << pathString << endl;
               abort();
            }

            while (getline(fi, line) && all_of(line.begin(), line.end(), [](char c) { return c == ' ' || isdigit(c); })) {
               stringstream css(line);
               unsigned int t, a, b, c;
               while (css >> t >> a >> b >> c) {
                  if (!(t == 3)) {
                     cerr << "(IONOSPHERE) Non-triangular cell encountered, \"" << line << "\" in " << pathString << endl;
                     abort();
                  }
                  for (int v : {a, b, c}) {
                     if (v < 0 || (unsigned int)v >= nodes.size()) {
                        cerr << "(IONOSPHERE) Error vertex number out of bounds, " << v << " in \"" << line << "\" in " << pathString << endl;
                        abort();
                     }
                  }
                  Element newElement;
                  newElement.corners = {a, b, c};
                  elements.push_back(newElement);
               }
            }

            if (elements.size() != cellNum) {
               cerr << "(IONOSPHERE) Number of cells does not match file, expected " << cellNum << ", obtained " << elements.size() << " in " << pathString << endl;
               abort();
            }
         } else {
            cerr << "(IONOSPHERE) Could not read CELLS field \"" << line << "\"" << " in " << pathString << endl;
            abort();
         }

      } else {
         cerr << "(IONOSPHERE) Unknown ionosphere grid mesh file format " << path.extension() << endl;
         abort();
      }

      updateConnectivity();
   }

   // Find the neighbouring element of the one with index e, that is sharing the
   // two corner nodes n1 and n2
   //
   //            2 . . . . . . . .*
   //           /  \             .
   //          /    \   neigh   .
   //         /      \   bour  .
   //        /   e    \       .
   //       /          \     .
   //      /            \   .
   //     /              \ .
   //    0----------------1
   //
   int32_t SphericalTriGrid::findElementNeighbour(uint32_t e, int n1, int n2) {
      Element& el = elements[e];

      Node& node1 = nodes[el.corners[n1]];
      Node& node2 = nodes[el.corners[n2]];

      for (uint n1e = 0; n1e < node1.numTouchingElements; n1e++) {
         if (node1.touchingElements[n1e] == e)
            continue; // Skip ourselves.

         for (uint n2e = 0; n2e < node2.numTouchingElements; n2e++) {
            if (node1.touchingElements[n1e] == node2.touchingElements[n2e]) {
               return node1.touchingElements[n1e];
            }
         }
      }

      // No neighbour found => Apparently, the neighbour is refined and doesn't
      // exist at this scale. Good enough for us.
      return -1;
   }

   // Find the mesh node closest to the given coordinates.
   uint32_t SphericalTriGrid::findNodeAtCoordinates(std::array<Real, 3> x) {

      // Project onto sphere
      Real L = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
      for (int c = 0; c < 3; c++) {
         x[c] *= Ionosphere::innerRadius / L;
      }

      uint32_t node = 0;
      uint32_t nextNode = 0;

      // TODO: For spherical fibonacci meshes, this can be accelerated by
      // doing an iSF lookup

      // Iterate through nodes to find the closest one
      while (true) {

         node = nextNode;

         // This nodes' distance to our target point
         std::array<Real, 3> deltaX({x[0] - nodes[node].x[0], x[1] - nodes[node].x[1], x[2] - nodes[node].x[2]});
         Real minDist = sqrt(deltaX[0] * deltaX[0] + deltaX[1] * deltaX[1] + deltaX[2] * deltaX[2]);

         // Iterate through our neighbours
         for (uint i = 0; i < nodes[node].numTouchingElements; i++) {
            for (int j = 0; j < 3; j++) {
               uint32_t thatNode = elements[nodes[node].touchingElements[i]].corners[j];
               if (thatNode == node || thatNode == nextNode) {
                  continue;
               }

               // If it is closer, continue there.
               deltaX = {x[0] - nodes[thatNode].x[0], x[1] - nodes[thatNode].x[1], x[2] - nodes[thatNode].x[2]};
               Real thatDist = sqrt(deltaX[0] * deltaX[0] + deltaX[1] * deltaX[1] + deltaX[2] * deltaX[2]);
               if (thatDist < minDist) {
                  minDist = thatDist;
                  nextNode = thatNode;
               }
            }
         }

         // Didn't find a closer one, use this one.
         if (nextNode == node) {
            break;
         }
      }

      return node;
   }

   // Subdivide mesh within element e
   // The element gets replaced by four new ones:
   //
   /*            2                      2
   //           /  \                   /  \
   //          /    \                 / 2  \
   //         /      \               /      \
   //        /        \     ==>     2--------1
   //       /          \           / \  3  /  \
   //      /            \         / 0 \   / 1  \
   //     /              \       /     \ /      \
   //    0----------------1     0-------0--------1
   */
   // And three new nodes get created at the interfaces,
   // unless they already exist.
   // The new center element (3) replaces the old parent element in place.
   void SphericalTriGrid::subdivideElement(uint32_t e) {

      phiprof::Timer timer{"ionosphere-subdivideElement"};
      Element& parentElement = elements[e];

      // 4 new elements
      std::array<Element, 4> newElements;
      for (int i = 0; i < 4; i++) {
         newElements[i].refLevel = parentElement.refLevel + 1;
      }

      // (up to) 3 new nodes
      std::array<uint32_t, 3> edgeNodes;
      for (int i = 0; i < 3; i++) { // Iterate over the edges of the triangle

         // Taking the two nodes on that edge
         Node& n1 = nodes[parentElement.corners[i]];
         Node& n2 = nodes[parentElement.corners[(i + 1) % 3]];

         // Find the neighbour in that direction
         int32_t ne = findElementNeighbour(e, i, (i + 1) % 3);

         if (ne == -1) { // Neighbour is refined already, node should already exist.

            // Find it.
            int32_t insertedNode = -1;

            // First assemble a list of candidates from all elements touching
            // that corner at the next refinement level
            std::set<uint32_t> candidates;
            for (uint en = 0; en < n1.numTouchingElements; en++) {
               if (elements[n1.touchingElements[en]].refLevel == parentElement.refLevel + 1) {
                  for (int k = 0; k < 3; k++) {
                     candidates.emplace(elements[n1.touchingElements[en]].corners[k]);
                  }
               }
            }
            // Then match that list from the second corner
            for (uint en = 0; en < n2.numTouchingElements; en++) {
               if (elements[n2.touchingElements[en]].refLevel == parentElement.refLevel + 1) {
                  for (int k = 0; k < 3; k++) {
                     if (candidates.count(elements[n2.touchingElements[en]].corners[k]) > 0) {
                        insertedNode = elements[n2.touchingElements[en]].corners[k];
                     }
                  }
               }
            }
            if (insertedNode == -1) {
               cerr << "(IONOSPHERE) Warning: did not find neighbouring split node when trying to refine "
                    << "element " << e << " on edge " << i << " with nodes ("
                    << parentElement.corners[0] << ", " << parentElement.corners[1] << ", " << parentElement.corners[2]
                    << ")" << endl;
               insertedNode = 0;
            }

            // Double-check that this node currently has 4 touching elements
            if (nodes[insertedNode].numTouchingElements != 4) {
               cerr << "(IONOSPHERE) Warning: mesh topology screwup when refining: node " << insertedNode
                    << " is touching " << nodes[insertedNode].numTouchingElements << " elements, should be 4." << endl;
            }

            // Add the other 2
            nodes[insertedNode].touchingElements[4] = elements.size() + i;
            nodes[insertedNode].touchingElements[5] = elements.size() + (i + 1) % 3;

            // Now that node touches 6 elements.
            nodes[insertedNode].numTouchingElements = 6;

            edgeNodes[i] = insertedNode;

         } else { // Neighbour is not refined, add a node here.
            Node newNode;

            // Node coordinates are in the middle of the two parents
            for (int c = 0; c < 3; c++) {
               newNode.x[c] = 0.5 * (n1.x[c] + n2.x[c]);
            }
            // Renormalize to sit on the circle
            normalizeRadius(newNode, Ionosphere::innerRadius);

            // This node has four touching elements: the old neighbour and 3 of the new ones
            newNode.numTouchingElements = 4;
            newNode.touchingElements[0] = ne;
            newNode.touchingElements[1] = e; // Center element
            newNode.touchingElements[2] = elements.size() + i;
            newNode.touchingElements[3] = elements.size() + (i + 1) % 3;

            nodes.push_back(newNode);
            edgeNodes[i] = nodes.size() - 1;
         }
      }

      // Now set the corners of the new elements
      newElements[0].corners[0] = parentElement.corners[0];
      newElements[0].corners[1] = edgeNodes[0];
      newElements[0].corners[2] = edgeNodes[2];
      newElements[1].corners[0] = edgeNodes[0];
      newElements[1].corners[1] = parentElement.corners[1];
      newElements[1].corners[2] = edgeNodes[1];
      newElements[2].corners[0] = edgeNodes[2];
      newElements[2].corners[1] = edgeNodes[1];
      newElements[2].corners[2] = parentElement.corners[2];
      newElements[3].corners[0] = edgeNodes[0];
      newElements[3].corners[1] = edgeNodes[1];
      newElements[3].corners[2] = edgeNodes[2];

      // And references of the corners are replaced to point
      // to the new child elements
      for (int n = 0; n < 3; n++) {
         Node& cornerNode = nodes[parentElement.corners[n]];
         for (uint i = 0; i < cornerNode.numTouchingElements; i++) {
            if (cornerNode.touchingElements[i] == e) {
               cornerNode.touchingElements[i] = elements.size() + n;
            }
         }
      }

      // The center element replaces the original one
      elements[e] = newElements[3];
      // Insert the other new elements at the end of the list
      for (int i = 0; i < 3; i++) {
         elements.push_back(newElements[i]);
      }
   }

   // Fractional energy dissipation rate for a isotropic beam, based on Rees (1963), figure 1
   static Real ReesIsotropicLambda(Real x) {
      static const Real P[7] = {-11.639, 32.1133, -30.8543, 14.6063, -6.3375, 0.6138, 1.4946};
      Real lambda = (((((P[0] * x + P[1]) * x + P[2]) * x + P[3]) * x + P[4]) * x + P[5]) * x + P[6];
      if (x > 1. || lambda < 0) {
         return 0;
      }
      return lambda;
   }

   // Energy dissipasion function based on Sergienko & Ivanov (1993), eq. A2
   static Real SergienkoIvanovLambda(Real E0, Real Chi) {

      struct SergienkoIvanovParameters {
         Real E; // in eV
         Real C1;
         Real C2;
         Real C3;
         Real C4;
      };

      // clang-format off
      const static SergienkoIvanovParameters SIparameters[] = {
         {50,  0.0409,   1.072, -0.0641, -1.054},
         {100, 0.0711,   0.899, -0.171,  -0.720},
         {500, 0.130,    0.674, -0.271,  -0.319},
         {1000,0.142,    0.657, -0.277,  -0.268}
      };
      // clang-format on

      Real C1 = 0;
      Real C2 = 0;
      Real C3 = 0;
      Real C4 = 0;
      if (E0 <= SIparameters[0].E) {
         C1 = SIparameters[0].C1;
         C2 = SIparameters[0].C2;
         C3 = SIparameters[0].C3;
         C4 = SIparameters[0].C4;
      } else if (E0 >= SIparameters[3].E) {
         C1 = SIparameters[3].C1;
         C2 = SIparameters[3].C2;
         C3 = SIparameters[3].C3;
         C4 = SIparameters[3].C4;
      } else {
         for (int i = 0; i < 3; i++) {
            if (SIparameters[i].E < E0 && SIparameters[i + 1].E > E0) {
               Real interp = (E0 - SIparameters[i].E) / (SIparameters[i + 1].E - SIparameters[i].E);
               C1 = (1. - interp) * SIparameters[i].C1 + interp * SIparameters[i + 1].C1;
               C2 = (1. - interp) * SIparameters[i].C2 + interp * SIparameters[i + 1].C2;
               C3 = (1. - interp) * SIparameters[i].C3 + interp * SIparameters[i + 1].C3;
               C4 = (1. - interp) * SIparameters[i].C4 + interp * SIparameters[i + 1].C4;
            }
         }
      }
      return (C2 + C1 * Chi) * exp(C4 * Chi + C3 * Chi * Chi);
   }

   /* Read atmospheric model file in MSIS format.
    * Based on the table data, precalculate and fill the ionisation production lookup table
    */
   void SphericalTriGrid::readAtmosphericModelFile(const char* filename) {

      phiprof::Timer timer{"ionosphere-readAtmosphericModelFile"};
      // These are the only height values (in km) we are actually interested in
      // clang-format off
      static const float alt[numAtmosphereLevels] = {
         66, 68, 71, 74, 78, 82, 87, 92, 98, 104, 111,
         118, 126, 134, 143, 152, 162, 172, 183, 194
      };
      // clang-format on

      // Open file, read in
      ifstream in(filename);
      if (!in) {
         cerr << "(ionosphere) WARNING: Atmospheric Model file " << filename << " could not be opened: " << strerror(errno) << endl;
         cerr << "(ionosphere) All atmospheric values will be zero, and there will be no ionization!" << endl;
      }
      int altindex = 0;
      Real integratedDensity = 0;
      Real prevDensity = 0;
      Real prevAltitude = 0;
      std::vector<std::array<Real, 5>> MSISvalues;
      while (in) {
         Real altitude, massdensity, Odensity, N2density, O2density, neutralTemperature;
         in >> altitude >> Odensity >> N2density >> O2density >> massdensity >> neutralTemperature;

         integratedDensity += (altitude - prevAltitude) * 1000 * 0.5 * (massdensity + prevDensity);
         // Ion-neutral scattering frequencies (from Schunk and Nagy, 2009, Table 4.5)
         Real nui = 1e-17 * (3.67 * Odensity + 5.14 * N2density + 2.59 * O2density);
         // Elctron-neutral scattering frequencies (Same source, Table 4.6)
         Real nue = 1e-17 * (8.9 * Odensity + 2.33 * N2density + 18.2 * O2density);
         prevAltitude = altitude;
         prevDensity = massdensity;
         MSISvalues.push_back({altitude, massdensity, nui, nue, integratedDensity});
      }

      // Iterate through the read data and linearly interpolate
      for (unsigned int i = 1; i < MSISvalues.size(); i++) {
         Real altitude = MSISvalues[i][0];

         // When we encounter one of our reference layers, record its values
         while (altindex < numAtmosphereLevels && altitude >= alt[altindex]) {
            Real interpolationFactor = (alt[altindex] - MSISvalues[i - 1][0]) / (MSISvalues[i][0] - MSISvalues[i - 1][0]);

            AtmosphericLayer newLayer;
            newLayer.altitude = alt[altindex];                                                                                    // in km
            newLayer.density  = fmax((1.-interpolationFactor) * MSISvalues[i-1][1] + interpolationFactor * MSISvalues[i][1], 0.); // kg/m^3
            newLayer.depth    = fmax((1.-interpolationFactor) * MSISvalues[i-1][4] + interpolationFactor * MSISvalues[i][4], 0.); // kg/m^2
            newLayer.nui      = fmax((1.-interpolationFactor) * MSISvalues[i-1][2] + interpolationFactor * MSISvalues[i][2], 0.); // m^-3 s^-1
            newLayer.nue      = fmax((1.-interpolationFactor) * MSISvalues[i-1][3] + interpolationFactor * MSISvalues[i][3], 0.); // m^-3 s^-1
            atmosphere[altindex++] = newLayer;
         }
      }

      // Now we have integrated density from the bottom of the atmosphere in the depth field.
      // Flip it around.
      for (int h = 0; h < numAtmosphereLevels; h++) {
         atmosphere[h].depth = integratedDensity - atmosphere[h].depth;
      }

      // Calculate Hall and Pedersen conductivity coefficient based on charge carrier density
      const Real Bval = 5e-5;// TODO: Hardcoded B strength here?
      const Real NO_gyroFreq = physicalconstants::CHARGE * Bval / (31*physicalconstants::MASS_PROTON); // Ion (NO+) gyration frequency
      const Real e_gyroFreq = physicalconstants::CHARGE * Bval / (physicalconstants::MASS_ELECTRON); // Elctron gyration frequency
      for(int h=0; h<numAtmosphereLevels; h++) {
         Real sigma_i = physicalconstants::CHARGE*physicalconstants::CHARGE / ((31.*physicalconstants::MASS_PROTON)  * atmosphere[h].nui);
         Real sigma_e = physicalconstants::CHARGE*physicalconstants::CHARGE / (     physicalconstants::MASS_ELECTRON * atmosphere[h].nue);
         atmosphere[h].pedersencoeff = sigma_i * (atmosphere[h].nui * atmosphere[h].nui) /( atmosphere[h].nui*atmosphere[h].nui + NO_gyroFreq*NO_gyroFreq)
                                     + sigma_e * (atmosphere[h].nue * atmosphere[h].nue) / (atmosphere[h].nue*atmosphere[h].nue + e_gyroFreq*e_gyroFreq);
         atmosphere[h].hallcoeff = -sigma_i * (atmosphere[h].nui * NO_gyroFreq) / (atmosphere[h].nui*atmosphere[h].nui + NO_gyroFreq*NO_gyroFreq)
                                  + sigma_e * (atmosphere[h].nue * e_gyroFreq)  / (atmosphere[h].nue*atmosphere[h].nue + e_gyroFreq*e_gyroFreq);

         atmosphere[h].parallelcoeff = sigma_e;
      }

      // Energies of particles that sample the production array
      // are logspace-distributed from 10^-1 to 10^2.3 keV
      std::array<Real, SBC::productionNumParticleEnergies + 1> particle_energy; // In KeV
      for (int e = 0; e < SBC::productionNumParticleEnergies; e++) {
         // TODO: Hardcoded constants. Make parameter?
         particle_energy[e] = pow(10.0, -1. + e * (2.3 + 1.) / (SBC::productionNumParticleEnergies - 1));
      }
      particle_energy[SBC::productionNumParticleEnergies] = 2 * particle_energy[SBC::productionNumParticleEnergies - 1] - particle_energy[SBC::productionNumParticleEnergies - 2];

      // Precalculate scattering rates
      const Real eps_ion_keV = 0.035; // Energy required to create one ion
      std::array<std::array<Real, numAtmosphereLevels>, SBC::productionNumParticleEnergies> scatteringRate;
      for (int e = 0; e < SBC::productionNumParticleEnergies; e++) {

         Real electronRange = 0.;
         Real rho_R = 0.;
         switch (ionizationModel) {
         case Rees1963:
            electronRange = 4.57e-5 * pow(particle_energy[e], 1.75); // kg m^-2
            // Integrate downwards through the atmosphere to find density at depth=1
            for (int h = numAtmosphereLevels - 1; h >= 0; h--) {
               if (atmosphere[h].depth / electronRange > 1) {
                  rho_R = atmosphere[h].density;
                  break;
               }
            }
            if (rho_R == 0.) {
               rho_R = atmosphere[0].density;
            }
            break;
         case Rees1989:
            // From Rees, M. H. (1989), q 3.4.4
            electronRange = 4.3e-6 + 5.36e-5 * pow(particle_energy[e], 1.67); // kg m^-2
            break;
         case SergienkoIvanov:
            electronRange = 1.64e-5 * pow(particle_energy[e], 1.67) * (1. + 9.48e-2 * pow(particle_energy[e], -1.57));
            break;
         case Robinson2020:
         case Juusola2025:
         case GITMoneWay:
         case FixedSigma:
            // We don't need to actually do anything about the atmosphere here, and can just bail out.
            return;
         default:
            cerr << "(IONOSPHERE) Invalid value for Ionization model." << endl;
            abort();
         }

         for (int h = 0; h < numAtmosphereLevels; h++) {
            Real lambda;
            Real rate = 0;
            switch (ionizationModel) {
            case Rees1963:
               // Rees et al 1963, eq. 1
               lambda = ReesIsotropicLambda(atmosphere[h].depth / electronRange);
               rate = particle_energy[e] / (electronRange / rho_R) / eps_ion_keV * lambda * atmosphere[h].density / integratedDensity;
               break;
            case Rees1989:
               // Rees 1989, eq. 3.3.7 / 3.3.8
               lambda = ReesIsotropicLambda(atmosphere[h].depth / electronRange);
               rate = particle_energy[e] * lambda * atmosphere[h].density / electronRange / eps_ion_keV;
               break;
            case SergienkoIvanov:
               lambda = SergienkoIvanovLambda(particle_energy[e] * 1000., atmosphere[h].depth / electronRange);
               rate = atmosphere[h].density / eps_ion_keV * particle_energy[e] * lambda / electronRange; // TODO: Albedo flux?
               break;
            case Robinson2020:
            case Juusola2025:
            case GITMoneWay:
            case FixedSigma:
               // We don't need to actually do anything about the atmosphere here, and can just bail out.
               return;
            }
            scatteringRate[e][h] = max(0., rate); // m^-1
         }
      }

      // Fill ionisation production table
      std::array<Real, SBC::productionNumParticleEnergies> differentialFlux; // Differential flux

      for (int e = 0; e < productionNumAccEnergies; e++) {

         const Real productionAccEnergyStep = (log10(productionMaxAccEnergy) - log10(productionMinAccEnergy)) / productionNumAccEnergies;
         Real accenergy = pow(10., productionMinAccEnergy + e * (productionAccEnergyStep)); // In KeV

         for (int t = 0; t < productionNumTemperatures; t++) {
            const Real productionTemperatureStep = (log10(productionMaxTemperature) - log10(productionMinTemperature)) / productionNumTemperatures;
            Real tempenergy = pow(10, productionMinTemperature + t * productionTemperatureStep); // In KeV

            for (int p = 0; p < SBC::productionNumParticleEnergies; p++) {
               // TODO: Kappa distribution here? Now only going for maxwellian
               Real energyparam = (particle_energy[p] - accenergy) / tempenergy; // = E_p / (kB T)

               if (particle_energy[p] > accenergy) {
                  Real deltaE = (particle_energy[p + 1] - particle_energy[p]) * 1e3 * physicalconstants::CHARGE; // dE in J

                  differentialFlux[p] = sqrt(1. / (2. * M_PI * physicalconstants::MASS_ELECTRON)) * particle_energy[p] / tempenergy / sqrt(tempenergy * 1e3 * physicalconstants::CHARGE) * deltaE *
                                        exp(-energyparam); // m / s  ... multiplied with density, this yields a flux 1/m^2/s
               } else {
                  differentialFlux[p] = 0;
               }
            }
            for (int h = 0; h < numAtmosphereLevels; h++) {
               productionTable[h][e][t] = 0;
               for (int p = 0; p < SBC::productionNumParticleEnergies; p++) {
                  productionTable[h][e][t] += scatteringRate[p][h] * differentialFlux[p];
               }
            }
         }
      }
   }

   /*!< Store the value of the magnetic field at the node.*/
   void SphericalTriGrid::storeNodeB() {
      for (uint n = 0; n < nodes.size(); n++) {
         nodes[n].parameters[NODE_BX] = /*SBC::*/ dipoleField(nodes[n].x[0], nodes[n].x[1], nodes[n].x[2], X, 0, X) + /*SBC::*/ BGB[0];
         nodes[n].parameters[NODE_BY] = /*SBC::*/ dipoleField(nodes[n].x[0], nodes[n].x[1], nodes[n].x[2], Y, 0, Y) + /*SBC::*/ BGB[1];
         nodes[n].parameters[NODE_BZ] = /*SBC::*/ dipoleField(nodes[n].x[0], nodes[n].x[1], nodes[n].x[2], Z, 0, Z) + /*SBC::*/ BGB[2];
      }
   }

   /* Look up the free electron production rate in the ionosphere, given the atmospheric height index,
    * particle energy after the ionospheric potential drop and inflowing distribution temperature */
   Real SphericalTriGrid::lookupProductionValue(int heightindex, Real energy_keV, Real temperature_keV) {
      Real normEnergy = (log10(energy_keV) - log10(productionMinAccEnergy)) / (log10(productionMaxAccEnergy) - log10(productionMinAccEnergy));
      if (normEnergy < 0) {
         normEnergy = 0;
      }
      Real normTemperature = (log10(temperature_keV) - log10(productionMinTemperature)) / (log(productionMaxTemperature) - log(productionMinTemperature));
      if (normTemperature < 0) {
         normTemperature = 0;
      }

      // Interpolation bin and parameters
      normEnergy *= productionNumAccEnergies;
      int energyindex = int(float(normEnergy));
      if (energyindex < 0) {
         energyindex = 0;
         normEnergy = 0;
      }
      if (energyindex > productionNumAccEnergies - 2) {
         energyindex = productionNumAccEnergies - 2;
         normEnergy = 0;
      }
      float t = normEnergy - floor(normEnergy);

      normTemperature *= productionNumTemperatures;
      int temperatureindex = int(float(normTemperature));
      float s = normTemperature - floor(normTemperature);
      if (temperatureindex < 0) {
         temperatureindex = 0;
         normTemperature = 0;
      }
      if (temperatureindex > productionNumTemperatures - 2) {
         temperatureindex = productionNumTemperatures - 2;
         normTemperature = 0;
      }

      // Lookup production rate by linearly interpolating table.
      return (productionTable[heightindex][energyindex][temperatureindex]*(1.-t) +
              productionTable[heightindex][energyindex+1][temperatureindex] * t) * (1.-s) +
             (productionTable[heightindex][energyindex][temperatureindex+1]*(1.-t) +
              productionTable[heightindex][energyindex+1][temperatureindex+1] * t) * s ;
   }

   /* Estimate the magnetospheric electron precipitation energy flux (in W/m^2) from
    * mass density, electron temperature and potential difference.
    *
    * TODO: This is the coarse MHD estimate, lacking a better approximation. Should this
    * instead use the precipitation data reducer?
    */
   void SphericalTriGrid::calculatePrecipitation() {

      for (uint n = 0; n < nodes.size(); n++) {
         Real ne = nodes[n].electronDensity();
         Real electronEnergy = nodes[n].electronTemperature() * physicalconstants::K_B;
         Real potential = nodes[n].deltaPhi();

         nodes[n].parameters[ionosphereParameters::PRECIP] = (ne / sqrt(2. * M_PI * physicalconstants::MASS_ELECTRON * electronEnergy))
            * (2. * electronEnergy * electronEnergy + 2 * physicalconstants::CHARGE * potential * electronEnergy
                  + (physicalconstants::CHARGE * potential)*(physicalconstants::CHARGE * potential));
      }
   }

   /* Calculate the conductivity tensor for every grid node, based on the
    * given F10.7 photospheric flux as a solar activity proxy.
    *
    * This assumes the FACs have already been coupled into the grid.
    *
    * If refillTensorAtRestart is true, we don't recompute precipitation and
    * integration, we just refill the tensor from the sigmas as read from
    * restart. That is necessary so ig_inplanecurrent has non-zero data if an
    * output file is written after restart and before the next ionosphere
    * solution step.
    */
   void SphericalTriGrid::calculateConductivityTensor(const Real F10_7, const Real recombAlpha, const Real backgroundIonisation, const bool refillTensorAtRestart /*=false*/
   ) {
      phiprof::Timer timer{"ionosphere-calculateConductivityTensor"};

      // At restart we have SIGMAP, SIGMAH and SIGMAPARALLEL read in from the restart file already, no need to update here.
      if (!refillTensorAtRestart) {
         // Ranks that don't participate in ionosphere solving skip this function outright
         if (!isCouplingInwards && !isCouplingOutwards) {
            return;
         }

         calculatePrecipitation();
         if (ionosphereGrid.ionizationModel == Robinson2020) {
            // In the Robinson (2020) model, conductivity gets directly calculated from FACs.
            // DOI: doi/10.1029/2020JA028008
            const static std::array<Real, 3> SigmaP0d_coefficients = {5.0, -0.8,  60.9};
            const static std::array<Real, 3> SigmaP0u_coefficients = {4.2,  1.1, 318.6};
            const static std::array<Real, 3> SigmaH0d_coefficients = {7.7, -1.8, 139.0};
            const static std::array<Real, 3> SigmaH0u_coefficients = {8.7,  4.6, 327.1};

            const static std::array<Real, 3> SigmaP1d_coefficients = {-3.2,  -3.6,  21.9};
            const static std::array<Real, 3> SigmaP1u_coefficients = { 6.8,  -1.5, 184.9};
            const static std::array<Real, 3> SigmaH1d_coefficients = {-7.3,   5.6, 100.9};
            const static std::array<Real, 3> SigmaH1u_coefficients = {14.8, -10.4, 129.9};

            // MLT interpolation (eq 7 from the paper)
            auto interpolate_robinson = [](const std::array<Real, 3>& variable, Real MLT) -> Real {
               return variable[0] + variable[1] * cos(variable[2] / 180. * M_PI + MLT);
            };

            // Smooth (cubic hermite) interpolation between two curves a and b, x is clamped to [-1; 1]
            auto smoothstep = [](Real a, Real b, Real x) -> Real {
               x = 0.5 * (x + 1);
               x = std::clamp((x - a) / (b - a), 0., 1.);
               x = x * x * (3 - 2 * x);
               return (1. - x) * a + x * b;
            };

            for (uint n = 0; n < nodes.size(); n++) {

               Real MLT = atan2(nodes[n].x[1], nodes[n].x[0]);

               // Calculate FAC density through this node
               Real area = 0;
               for (uint e = 0; e < nodes[n].numTouchingElements; e++) {
                  area += elementArea(nodes[n].touchingElements[e]);
               }
               area /= 3.; // As every element has 3 corners, don't double-count areas

               // The Robinson model wants FACS in microAmperes / m^2
               Real FAC = 1e6 * nodes[n].parameters[ionosphereParameters::SOURCE] / area;

               // Get A, B and C factor by interpolation
               // Note: Positive FAC value -> downwards FACs.
               Real SigmaH0 = smoothstep(interpolate_robinson(SigmaH0u_coefficients, MLT), interpolate_robinson(SigmaH0d_coefficients, MLT), FAC / 0.1);
               Real SigmaH1 = smoothstep(interpolate_robinson(SigmaH1u_coefficients, MLT), interpolate_robinson(SigmaH1d_coefficients, MLT), FAC / 0.1);
               Real SigmaP0 = smoothstep(interpolate_robinson(SigmaP0u_coefficients, MLT), interpolate_robinson(SigmaP0d_coefficients, MLT), FAC / 0.1);
               Real SigmaP1 = smoothstep(interpolate_robinson(SigmaP1u_coefficients, MLT), interpolate_robinson(SigmaP1d_coefficients, MLT), FAC / 0.1);

               nodes[n].parameters[ionosphereParameters::SIGMAP] = SigmaP0 + SigmaP1 * FAC;
               nodes[n].parameters[ionosphereParameters::SIGMAH] = SigmaH0 + SigmaH1 * FAC;
               // TODO: What do we do about SIGMAPARALLEL?
            }
         } else if (ionosphereGrid.ionizationModel == Juusola2025) {

            // Ionosoheric Sigma calculation functions from
            // Juusola et al. 2025.
            // Coefficients are in ionosphere_tables.h
            // Note: MLT is in hours
            std::function<Real(Real)> c4P = [](Real MLT) {
               MLT = fmod(MLT, 24.);
               int sector = MLT;
               Real interpolant = MLT - sector;
               return (1. - interpolant) * c4P_values[sector] + interpolant * c4P_values[(sector + 1) % 24];
            };

            std::function<Real(Real)> c5P = [](Real MLT) {
               MLT = fmod(MLT, 24.);
               int sector = MLT;
               Real interpolant = MLT - sector;
               return (1. - interpolant) * c5P_values[sector] + interpolant * c5P_values[(sector + 1) % 24];
            };

            std::function<Real(Real)> c4H = [](Real MLT) {
               MLT = fmod(MLT, 24.);
               int sector = MLT;
               Real interpolant = MLT - sector;
               return (1. - interpolant) * c4H_values[sector] + interpolant * c4H_values[(sector + 1) % 24];
            };

            std::function<Real(Real)> c5H = [](Real MLT) {
               MLT = fmod(MLT, 24.);
               int sector = MLT;
               Real interpolant = MLT - sector;
               return (1. - interpolant) * c5H_values[sector] + interpolant * c5H_values[(sector + 1) % 24];
            };

            // Eigen vector and matrix for solving
            // Each current-density vector lives in the circumcentre of each triangle
            // The constraints are calculated on each node
            Eigen::VectorXd vJ(2 * elements.size());            // 2 * elements.size() because we have two components of J in every element
            Eigen::VectorXd vRHS1(nodes.size() + nodes.size()); // Right hand side for divergence-free system
            Eigen::VectorXd vRHS2(nodes.size() + nodes.size()); // Right hand side for curl-free system
            Eigen::SparseMatrix<Real> curlSolverMatrix(vRHS1.size(), vJ.size());

            std::vector<Real> elementCorrectionFactors(elements.size());

            // First, solve curl-free inplane current system.
            // Use those currents to estimate sigma ratio.
            // Then, solve divergence-free part.
            // Finally, estimate Sigmas.

            // This formalism uses a cirumcentre-based current-density vector field.
            //
            // To calculate the divergence at a specific node, the current density is
            // first interpolated to all the edges subtended by this node by weighing
            // the current-density of the elements subtended by a particular edge by
            // the proportion of the distances from the circumcentres to the midpoint
            // of that edge, to the line connecting the two circumcentres. This line
            // will always be the perpendicular bisector of the common edge, thanks to
            // the fact that circumcentres are equidistant from the corners of a
            // triangle. Then, the dot product of the edge-interpolated current
            // densities with the edge parallel is taken, multiplied by the length of
            // the dual to this edge, and summed over all edges subtended by the node.
            //
            // Since the mesh is not flat, the edge vectors are be transformed to a
            // common coordinate system (XY plane at the north pole) before the dot
            // product is taken
            if (Eigen::loadMarket(curlSolverMatrix, "ionosphereSolverMatrix")) {

               for (unsigned int n = 0; n < nodes.size(); n++) {
                  vRHS1[n] = 0;
                  vRHS2[n] = nodes[n].parameters[ionosphereParameters::SOURCE];
               }

               for (unsigned int n = 0; n < nodes.size(); n++) {
                  vRHS1[n + nodes.size()] = ionosphereGrid.nodes[n].parameters[ionosphereParameters::SOURCE];
                  vRHS2[n + nodes.size()] = 0;
               }

            } else {
               // Divergence constraints
               for (uint gridNodeIndex = 0; gridNodeIndex < nodes.size(); gridNodeIndex++) {

                  // Divergence of divergence-free current
                  vRHS1[gridNodeIndex] = 0;

                  // Divergence of curl-free current
                  vRHS2[gridNodeIndex] = nodes[gridNodeIndex].parameters[ionosphereParameters::SOURCE];

                  for (uint32_t elLocalIndex = 0; elLocalIndex < nodes[gridNodeIndex].numTouchingElements; elLocalIndex++) {
                     SphericalTriGrid::Element& element = elements[nodes[gridNodeIndex].touchingElements[elLocalIndex]];

                     // Find the two other nodes on this element
                     int gridI = 0, gridJ = 0;
                     int localC = 0, localI = 0, localJ = 0;
                     for (int c = 0; c < 3; c++) {
                        if (element.corners[c] == gridNodeIndex) {
                           localC = c;
                           localI = (c + 1) % 3;
                           gridI = element.corners[localI];
                           localJ = (c + 2) % 3;
                           gridJ = element.corners[localJ];
                           break;
                        }
                     }

                     int32_t otherElementi = findElementNeighbour(nodes[gridNodeIndex].touchingElements[elLocalIndex], localC, localI);
                     int32_t otherElementj = findElementNeighbour(nodes[gridNodeIndex].touchingElements[elLocalIndex], localC, localJ);

                     Eigen::Vector3d circumcentrem = elementCircumcentre(nodes[gridNodeIndex].touchingElements[elLocalIndex]);
                     Eigen::Vector3d midpointmi = commonEdgeMidpoint(nodes[gridNodeIndex].touchingElements[elLocalIndex], otherElementi);
                     Real li = (circumcentrem - midpointmi).norm();

                     Eigen::Vector3d rm(nodes[gridNodeIndex].x.data());
                     Eigen::Vector3d ri(nodes[gridI].x.data());
                     Eigen::Vector3d rj(nodes[gridJ].x.data());
                     Eigen::Vector3d edge = (ri - rm) / (ri - rm).norm();

                     Eigen::Vector3d normalm = elementNormal(nodes[gridNodeIndex].touchingElements[elLocalIndex]);
                     Eigen::Vector3d edgem = Eigen::Quaterniond::FromTwoVectors(normalm, Eigen::Vector3d::UnitZ()).toRotationMatrix() * edge;

                     curlSolverMatrix.coeffRef(gridNodeIndex, 2 * nodes[gridNodeIndex].touchingElements[elLocalIndex]) += edgem(0) * li;
                     curlSolverMatrix.coeffRef(gridNodeIndex, 2 * nodes[gridNodeIndex].touchingElements[elLocalIndex] + 1) += edgem(1) * li;

                     Eigen::Vector3d midpointmj = commonEdgeMidpoint(nodes[gridNodeIndex].touchingElements[elLocalIndex], otherElementj);
                     Real lj = (circumcentrem - midpointmj).norm();

                     edge = (rj - rm) / (rj - rm).norm();

                     edgem = Eigen::Quaterniond::FromTwoVectors(normalm, Eigen::Vector3d::UnitZ()).toRotationMatrix() * edge;

                     curlSolverMatrix.coeffRef(gridNodeIndex, 2 * nodes[gridNodeIndex].touchingElements[elLocalIndex]) += edgem(0) * lj;
                     curlSolverMatrix.coeffRef(gridNodeIndex, 2 * nodes[gridNodeIndex].touchingElements[elLocalIndex] + 1) += edgem(1) * lj;
                  }
               }

               // The curl at a specific node is calculated by taking half the dot product
               // of the edges opposite to the node with the current-density of the
               // elements subtended by the node, multiplied by a consistent orientation.
               // Curl constraints
               for (uint n = 0; n < nodes.size(); n++) {

                  // Curl of divergence-free current
                  vRHS1[nodes.size() + n] = nodes[n].parameters[ionosphereParameters::SOURCE];

                  // Curl of curl-free current
                  vRHS2[nodes.size() + n] = 0;

                  for (uint32_t elLocalIndex = 0; elLocalIndex < nodes[n].numTouchingElements; elLocalIndex++) {
                     SphericalTriGrid::Element& element = elements[nodes[n].touchingElements[elLocalIndex]];

                     // Find the two other nodes on this element
                     int gridI = 0, gridJ = 0;
                     int localI = 0, localJ = 0;
                     for (int c = 0; c < 3; c++) {
                        if (element.corners[c] == n) {
                           localI = (c + 1) % 3;
                           gridI = element.corners[localI];
                           localJ = (c + 2) % 3;
                           gridJ = element.corners[localJ];
                           break;
                        }
                     }

                     Eigen::Vector3d normal = elementNormal(nodes[n].touchingElements[elLocalIndex]);
                     Eigen::Vector3d ri(nodes[gridI].x.data());
                     Eigen::Vector3d rj(nodes[gridJ].x.data());
                     Eigen::Vector3d rm(nodes[n].x.data());

                     Eigen::Vector3d edgemi = (ri - rm) / (ri - rm).norm();
                     edgemi = Eigen::Quaterniond::FromTwoVectors(normal, Eigen::Vector3d::UnitZ()).toRotationMatrix() * edgemi;

                     Eigen::Vector3d edgemj = (rj - rm) / (rj - rm).norm();
                     edgemj = Eigen::Quaterniond::FromTwoVectors(normal, Eigen::Vector3d::UnitZ()).toRotationMatrix() * edgemj;

                     Real orientation = edgemj.cross(edgemi).dot(normal) > 0 ? 1. : -1.;

                     Eigen::Vector3d outerEdge = orientation * (rj - ri) / (rj - ri).norm();
                     Real outerEdgeLength = (rj - ri).norm();
                     outerEdge = Eigen::Quaterniond::FromTwoVectors(normal, Eigen::Vector3d::UnitZ()).toRotationMatrix() * outerEdge;

                     curlSolverMatrix.coeffRef(nodes.size() + n, 2 * nodes[n].touchingElements[elLocalIndex]) += outerEdge(0) * outerEdgeLength / 2.;
                     curlSolverMatrix.coeffRef(nodes.size() + n, 2 * nodes[n].touchingElements[elLocalIndex] + 1) += outerEdge(1) * outerEdgeLength / 2.;
                  }
               }

               Eigen::saveMarket(curlSolverMatrix, "ionosphereSolverMatrix");
            }

            curlSolverMatrix.makeCompressed();

            // Solve curl-free currents.
            Eigen::LeastSquaresConjugateGradient<Eigen::SparseMatrix<Real>> solver;
            solver.compute(curlSolverMatrix);
            vJ = solver.solve(vRHS2);

            elementCurlFreeCurrent.resize(elements.size());
            elementDivFreeCurrent.resize(elements.size());
            for (uint el = 0; el < elements.size(); el++) {
               std::array<uint32_t, 3>& corners = elements[el].corners;
               Eigen::Vector3d r0(nodes[corners[0]].x.data());
               Eigen::Vector3d r1(nodes[corners[1]].x.data());
               Eigen::Vector3d r2(nodes[corners[2]].x.data());

               Eigen::Vector3d barycentre = (r0 + r1 + r2) / 3.;

               Eigen::Vector3d rotatedVJ = Eigen::Quaterniond::FromTwoVectors(Eigen::Vector3d::UnitZ(), barycentre.normalized()).toRotationMatrix() * Eigen::Vector3d(vJ[2 * el], vJ[2 * el + 1], 0);
               elementCurlFreeCurrent[el] = rotatedVJ;

               Real MLT = atan2(barycentre[1], barycentre[0]) * 12 / M_PI + 12;

               // Note: The coefficients want to be looked up in A/km, so we multiply by 1000
               Real correction = pow(c4H(MLT) / c4P(MLT) * 1000 * elementCurlFreeCurrent[el].norm(), 1. / (1. + c5P(MLT) - c5H(MLT))) / (1000 * elementCurlFreeCurrent[el].norm());
               elementCorrectionFactors[el] = correction;
            }

            // Apply correction to RHS for divergence-free current density (vRHS1)
            // Interpolate from elements to nodes via proportion of dual polygon contained
            for (uint n = 0; n < nodes.size(); n++) {

               Real totalA = 0;
               Real correction = 0;

               for (uint32_t el = 0; el < nodes[n].numTouchingElements; el++) {
                  Real A = areaInDualPolygon(n, nodes[n].touchingElements[el]);
                  totalA += A;
                  correction += elementCorrectionFactors[nodes[n].touchingElements[el]] * A;
               }
               correction /= totalA;

               // vRHS1[nodes.size()+n] = vRHS1[nodes.size()+n]*correction;
            }

            // Solve divergence-free system
            vJ = solver.solve(vRHS1);
            for (uint el = 0; el < elements.size(); el++) {
               std::array<uint32_t, 3>& corners = elements[el].corners;

               Eigen::Vector3d r0(nodes[corners[0]].x.data());
               Eigen::Vector3d r1(nodes[corners[1]].x.data());
               Eigen::Vector3d r2(nodes[corners[2]].x.data());

               Eigen::Vector3d barycentre = (r0 + r1 + r2) / 3.;

               Eigen::Vector3d rotatedVJ = Eigen::Quaterniond::FromTwoVectors(Eigen::Vector3d::UnitZ(), barycentre.normalized()).toRotationMatrix() * Eigen::Vector3d(vJ[2 * el], vJ[2 * el + 1], 0);
               elementDivFreeCurrent[el] = rotatedVJ;
            }

            // Next, evaluate Sigma as a function of inplane-J and MLT
            #pragma omp parallel for
            for (uint n = 0; n < nodes.size(); n++) {
               Eigen::Vector3d J{0, 0, 0};
               Eigen::Vector3d x(nodes[n].x.data());

               Real totalA = 0;
               for (uint32_t el = 0; el < nodes[n].numTouchingElements; el++) {
                  Real A = areaInDualPolygon(n, nodes[n].touchingElements[el]);
                  totalA += A;
                  J += elementDivFreeCurrent[nodes[n].touchingElements[el]] * A;
               }
               J /= totalA;

               Real MLT = atan2(x[1], x[0]) * 12 / M_PI + 12;

               // Formula 33 from Juusola et al 2025
               // (in A/km)
               J *= 1000;
               // cout << "J: " << J.norm() << endl;
               Real SigmaH = c4H(MLT) * pow(J.norm(), c5H(MLT));
               Real SigmaP = c4P(MLT) * pow(J.norm(), c5P(MLT));

               nodes[n].parameters[ionosphereParameters::SIGMAP] = SigmaP;
               nodes[n].parameters[ionosphereParameters::SIGMAH] = SigmaH;
            }

            // Perform distance transform on the mesh
            // Here we have, as temporary variables:
            // ZZPARAM -> index of closest node (so far)
            // PPARAM -> distance to boundary
            // cout << nodes[0].openFieldLine << endl;
            for (unsigned int n = 0; n < nodes.size(); n++) {
               if (nodes[n].openFieldLine == FieldTracing::TracingLineEndType::CLOSED) {
                  nodes[n].parameters[ionosphereParameters::ZZPARAM] = n;
                  nodes[n].parameters[ionosphereParameters::PPARAM] = 0;
               } else {
                  nodes[n].parameters[ionosphereParameters::ZZPARAM] = -1;
                  nodes[n].parameters[ionosphereParameters::PPARAM] = 6371e3;
               }
            }

            bool done = false;
            while (!done) {
               done = true;
               for (unsigned int n = 0; n < nodes.size(); n++) {
                  if (nodes[n].openFieldLine == FieldTracing::TracingLineEndType::CLOSED) {
                     continue; // Skip closed nodes
                  }
                  Eigen::Vector3d x(nodes[n].x.data());

                  for (unsigned int m = 0; m < nodes[n].numTouchingElements; m++) {
                     SphericalTriGrid::Element& element = elements[nodes[n].touchingElements[m]];
                     for (int c = 0; c < 3; c++) {
                        unsigned int i = element.corners[c];
                        if (i == n) {
                           continue;
                        }

                        if (nodes[i].openFieldLine == FieldTracing::TracingLineEndType::CLOSED) {
                           // Closed nodes can be probed directly
                           Eigen::Vector3d ox(nodes[i].x.data());
                           Real distance = (ox - x).norm();
                           if (distance < nodes[n].parameters[ionosphereParameters::PPARAM]) {
                              nodes[n].parameters[ionosphereParameters::PPARAM] = distance;
                              nodes[n].parameters[ionosphereParameters::ZZPARAM] = i;
                              done = false;
                           }
                        } else {
                           // Open nodes require inferred distance
                           // TODO: This should actually be geodetic distance, but maybe we can afford not to care
                           if (nodes[i].parameters[ionosphereParameters::ZZPARAM] == -1) {
                              // This node doesn't even have a distance yet, skipping.
                              // done = false;
                              continue;
                           }

                           Eigen::Vector3d ox(nodes[nodes[i].parameters[ionosphereParameters::ZZPARAM]].x.data());
                           Real distance = (ox - x).norm();
                           if (distance < nodes[n].parameters[ionosphereParameters::PPARAM]) {
                              nodes[n].parameters[ionosphereParameters::PPARAM] = distance;
                              nodes[n].parameters[ionosphereParameters::ZZPARAM] = nodes[i].parameters[ionosphereParameters::ZZPARAM];
                              done = false;
                           }
                        }
                     }
                  }
               }
            }

            #pragma omp parallel for
            for (unsigned int n = 0; n < nodes.size(); n++) {

               // Adjust sigmas based on distance value
               if (nodes[n].parameters[ionosphereParameters::PPARAM] > 300e3) { // TODO: Hardcoded 300km here
                  Real alpha = (nodes[n].parameters[ionosphereParameters::PPARAM] - 300e3) / 300e3;
                  nodes[n].parameters[ionosphereParameters::SIGMAP] *= exp(-alpha);
                  nodes[n].parameters[ionosphereParameters::SIGMAH] *= exp(-alpha);
               }

               // Drop-in replacement for cosine function for describing plasma
               // production at the height of max plasma production using the
               // Chapman function (which assumes the earth is round, not flat).
               //
               // The advantage of this approach is that the conductance gradient at the terminator is
               // more realistic. This is important since conductance gradients appear in the equations that
               // relate electric and magnetic fields. In addition, conductances above 90° sza are positive.
               // The code is based on table lookup, and does not calculate the Chapman function.
               // Author: S. M. Hatch (2024)
               // (Remember to include ionosphere_tables.h for the chapman function)
               auto altcos = [](Real sza) -> Real {
                  Real degrees = fabs(sza) / M_PI * 180;

                  // Clamp to table lookup range
                  degrees = max(0., degrees);
                  degrees = min(120., degrees);

                  int bin = degrees * 10.;
                  Real interpolant = bin - (degrees * 10.);
                  return (1. - interpolant) * chapman_euv_table[bin] + interpolant * chapman_euv_table[bin + 1];
               };

               // Also add solar contribution
               // Solar incidence parameter for calculating UV ionisation on the dayside
               Real coschi = nodes[n].x[0] / Ionosphere::innerRadius;
               Real chi = acos(coschi);
               Real qprime = altcos(chi);

               const Real F10_7 = 100;
               Real sigmaP_dayside = c1p * pow(F10_7, c2p) * pow(qprime, c3p);
               Real sigmaH_dayside = c1h * pow(F10_7, c2h) * pow(qprime, c3h);

               Real SigmaP = nodes[n].parameters[ionosphereParameters::SIGMAP];
               Real SigmaH = nodes[n].parameters[ionosphereParameters::SIGMAH];

               nodes[n].parameters[ionosphereParameters::SIGMAP] = sqrt(SigmaP * SigmaP + sigmaP_dayside * sigmaP_dayside + 0.625 * 0.625);
               nodes[n].parameters[ionosphereParameters::SIGMAH] = sqrt(SigmaH * SigmaH + sigmaH_dayside * sigmaH_dayside + 0.894 * 0.894);

               // TODO: We could instead directly calculate element conductivities using Whitney forms
               // and don't need to go via sigma averaging here.
               // clang-format off
               static const int epsilon[3][3][3] = {
                  {{0,0, 0}, { 0,0,1}, {0,-1,0}},
                  {{0,0,-1}, { 0,0,0}, {1, 0,0}},
                  {{0,1, 0}, {-1,0,0}, {0, 0,0}}
               };
               // clang-format on

               Eigen::Vector3d b(nodes[n].x.data());
               b.normalized();
               if (nodes[n].x[2] >= 0) {
                  b *= -1;
               }
               for (int i = 0; i < 3; i++) {
                  for (int j = 0; j < 3; j++) {
                     nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = SigmaP * (((i == j) ? 1. : 0.) - b[i] * b[j]);
                     for (int k = 0; k < 3; k++) {
                        nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= SigmaH * epsilon[i][j][k] * b[k];
                     }
                  }
               }
            }
         } else if (ionosphereGrid.ionizationModel == FixedSigma) {
            for (uint n = 0; n < nodes.size(); n++) {
               Real SigmaP = nodes[n].parameters[ionosphereParameters::SIGMAP] = Ionosphere::fixedSigmaP;
               Real SigmaH = nodes[n].parameters[ionosphereParameters::SIGMAH] = Ionosphere::fixedSigmaH;

               // Antisymmetric tensor epsilon_ijk
               // clang-format off
               static const int epsilon[3][3][3] = {
                  {{0,0, 0}, { 0,0,1}, {0,-1,0}},
                  {{0,0,-1}, { 0,0,0}, {1, 0,0}},
                  {{0,1, 0}, {-1,0,0}, {0, 0,0}}
               };
               // clang-format on

               Eigen::Vector3d b(nodes[n].x.data());
               b.normalized();
               if (nodes[n].x[2] >= 0) {
                  b *= -1;
               }
               for (int i = 0; i < 3; i++) {
                  for (int j = 0; j < 3; j++) {
                     nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = SigmaP * (((i == j) ? 1. : 0.) - b[i] * b[j]);
                     for (int k = 0; k < 3; k++) {
                        nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= SigmaH * epsilon[i][j][k] * b[k];
                     }
                  }
               }
            }
         } else if (ionosphereGrid.ionizationModel == GITMoneWay) {

#ifndef IONOSPHERE_EXTERNAL_COUPLING
            // Read GITM output file and fill into SigmaH and SigmaP
            if(rank == 0) {
               cerr << "(IONOSPHERE) External model coupling not enabled. Rebuild with IONOSPHERE_EXTERNAL COUPLING. Aborting." << endl;
            }
            abort();
#else /* IONOSPHERE_EXTERNAL_COUPLING */
            // Read GITM output file and fill into SigmaH and SigmaP
            hid_t file = H5Fopen(Ionosphere::externalITFile.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
            if(file == H5I_INVALID_HID) {
               if(rank == 0) {
                  cerr << "(IONOSPHERE) Opening external coupling file \"" << Ionosphere::externalITFile << "\" failed: " << strerror(errno) << endl;
               }
               abort();
            }

            // Longitude and latitude values
            hid_t lon_dataset = H5Dopen(file, "lon", H5P_DEFAULT);
            if(lon_dataset == H5I_INVALID_HID) {
               if(rank ==0) {
                  cerr << "(IONOSPHERE) Failed to load lon dataset from coupling file: " << strerror(errno) << endl;
                  abort();
               }
            }
            hid_t lat_dataset = H5Dopen(file, "lat", H5P_DEFAULT);
            if(lon_dataset == H5I_INVALID_HID) {
               if(rank ==0) {
                  cerr << "(IONOSPHERE) Failed to load lat dataset from coupling file: " << strerror(errno) << endl;
                  abort();
               }
            }
            hid_t time_dataset = H5Dopen(file, "time", H5P_DEFAULT);
            if(lon_dataset == H5I_INVALID_HID) {
               if(rank ==0) {
                  cerr << "(IONOSPHERE) Failed to load time dataset from coupling file: " << strerror(errno) << endl;
                  abort();
               }
            }

            unsigned int nlon = 0, nlat=0, ntime=0;
            {
               // Find grid size
               // Longitude
               hid_t lon_dspace = H5Dget_space(lon_dataset);
               int ndims = H5Sget_simple_extent_ndims(lon_dspace);
               if(ndims != 1) {
                  if(rank==0){
                     cerr << "(IONOSPHERE) Warning: lon dataspace dims != 1" << endl;
                  }
               }
               hsize_t dims[ndims];
               H5Sget_simple_extent_dims(lon_dspace, dims, NULL);
               nlon = dims[0];

               // Latitude
               hid_t lat_dspace = H5Dget_space(lat_dataset);
               ndims = H5Sget_simple_extent_ndims(lat_dspace);
               if(ndims != 1) {
                  if(rank==0){
                     cerr << "(IONOSPHERE) Warning: lat dataspace dims != 1" << endl;
                  }
               }
               dims[ndims];
               H5Sget_simple_extent_dims(lat_dspace, dims, NULL);
               nlat = dims[0];

               // Times in the file
               hid_t time_dspace = H5Dget_space(time_dataset);
               ndims = H5Sget_simple_extent_ndims(time_dspace);
               if(ndims != 1) {
                  if(rank==0){
                     cerr << "(IONOSPHERE) Warning: time dataspace dims != 1" << endl;
                  }
               }
               dims[ndims];
               H5Sget_simple_extent_dims(time_dspace, dims, NULL);
               ntime = dims[0];
            }
            if(rank==0) {
               cerr << "(IONOSPHERE) Found " << ntime << " Timesteps in " << Ionosphere::externalITFile << endl;
               cerr << "(IONOSPHERE) Found lat x long = [" << nlat << ", " << nlon << "] coordinate arrays in " << Ionosphere::externalITFile << endl;
            }

            // Load the latitudes and longitudes
            std::vector<double> lat_grid(nlat), lon_grid(nlon);
            if(H5Dread(lon_dataset, H5T_NATIVE_DOUBLE, H5S_BLOCK, H5S_ALL, H5P_DEFAULT, lon_grid.data()) < 0 ||
               H5Dread(lat_dataset, H5T_NATIVE_DOUBLE, H5S_BLOCK, H5S_ALL, H5P_DEFAULT, lat_grid.data()) < 0) {
               if(rank==0) {
                  cerr << "(IONOSPHERE) Loading latitude or longitude arrays failed: " << strerror(errno) << endl;
               }
               abort();
            }
            H5Dclose(lon_dataset);
            H5Dclose(lat_dataset);

            if(rank==0) {
               cerr << "(IONOSPHERE) external input file longitude range: [" << lon_grid[0] << ".." << lon_grid[nlon-1] <<"]: ";
               for(unsigned int i=0; i<nlon; i++) {
                  cerr << lon_grid[i] << ",";
               }
               cerr << endl;
               cerr << "(IONOSPHERE) external input file latitude range: [" << lat_grid[0] << ".." << lat_grid[nlat-1] <<"]: ";
               for(unsigned int i=0; i<nlat; i++) {
                  cerr << lat_grid[i] << ",";
               }
               cerr << endl;
            }

            // Load the actual sigma data
            std::vector<double> sigmaHfromFile(nlon*nlat), sigmaPfromFile(nlon*nlat);
            hid_t sigmaH_dataset = H5Dopen(file, "HalCond", H5P_DEFAULT);
            hid_t sigmaP_dataset = H5Dopen(file, "PedCond", H5P_DEFAULT);

            // TODO: This is assuming that both sigma datasets have the same dataspace, because anything else
            // would be silly.
            hid_t sigma_dataspace = H5Scopy(H5Dget_space(sigmaH_dataset));
            // TODO: Determine correct timestep
            hsize_t start[4] = {0,0,0,0};
            hsize_t length[4] = {1, nlon, nlat, 1};
            H5Sselect_hyperslab(sigma_dataspace, H5S_SELECT_SET, start, NULL, length,NULL);

            if(sigmaH_dataset == H5I_INVALID_HID || sigmaP_dataset == H5I_INVALID_HID) {
               if(rank==0) {
                  cerr << "(IONOSPHERE) Loading conductivity from \"" << Ionosphere::externalITFile << "\" failed: " << strerror(errno) << endl;
               }
               abort();
            }
            H5Dread(sigmaH_dataset, H5T_NATIVE_DOUBLE, H5S_BLOCK, sigma_dataspace, H5P_DEFAULT, sigmaHfromFile.data());
            H5Dread(sigmaP_dataset, H5T_NATIVE_DOUBLE, H5S_BLOCK, sigma_dataspace, H5P_DEFAULT, sigmaPfromFile.data());
            H5Sclose(sigma_dataspace);
            H5Dclose(sigmaH_dataset);
            H5Dclose(sigmaP_dataset);

            Real minH=100,minP=100,maxH=-100,maxP=-100;
            
            // Interpolate conductivities to node coordinates.
            for (uint n = 0; n < nodes.size(); n++) {
               Real node_latitude = -acos(nodes[n].x[2]/Ionosphere::innerRadius) / M_PI * 180. + 90.;
               Real node_longitude = atan2(nodes[n].x[1], nodes[n].x[0]) / M_PI * 180. + 180.;

               // Find the corresponding lat and long bin and set up interpolants
               // a and b
               unsigned int i=0;
               double b = -1.;
               if(node_latitude >= lat_grid[0] && node_latitude < lat_grid[nlat-1]) {
                  // Find latitude interpolant if we are inside the grid
                  for(i=0; i<nlat-1; i++) {
                     if(node_latitude < lat_grid[i+1]) {
                        b = (node_latitude - lat_grid[i]) / (lat_grid[i+1] - lat_grid[i]);
                        if(b > 1) {
                           cerr << "Node " << n << "lat = " << node_latitude << ", grid is " << lat_grid[i] << ".." << lat_grid[i+1] << endl;
                        }
                        break;
                     }
                  }
               }

               // Longitude wraps around
               unsigned int j=0;
               double a = -1.;
               if(node_longitude < lon_grid[0]) {
                  node_longitude += 360.;
               }
               for(j=0; j<nlon; j++) {
                  unsigned int j2 = (j+1)%nlon;
                  double l1 = lon_grid[j];
                  double l2 = lon_grid[j2];
                  if(l2 < l1) {
                     // Wrap around across the 0/360 seam
                     l2 += 360.;
                  }
                  if(node_longitude < l2) {
                     a = (node_longitude - l1) / (l2 - l1);
                     if(a > 1) {
                        cerr << "Node " << n << "lon = " << node_longitude << ", grid is " << l1 << ".." << l2 << endl;
                     }
                     break;
                  }
               }

               Real sigmaH, sigmaP;
               // Outside the grid, conductivities are zero
               if(b < 0) {
                  sigmaH = 0;
                  sigmaP = 0;
               } else {

                  //if(a > 1 || b > 1 || a < 0) {
                  //   if(rank==0) {
                  //      cerr << "(IONOSPHERE) node " << n << " at lat=" << node_latitude << ", lon=" << node_longitude << " has a=" << a << ", b=" << b << endl;
                  //   }
                  //}

                  // Interpolate conductivities to the nodes
                  // File layout after hyperslab read {1,nlon,nlat,1} of GITM's
                  // (time, lon, lat, lev) arrays is C order and longitude-major:
                  // sigma*fromFile[lonIdx * nlat + latIdx]
                  unsigned int jj = (j+1) % nlon; // Longitude wraps at the seam
                  sigmaH =(1.-a)*(1.-b)* sigmaHfromFile[j  * nlat + i    ] +
                              a *(1.-b)* sigmaHfromFile[jj * nlat + i    ] +
                          (1.-a)*    b * sigmaHfromFile[j  * nlat + (i+1)] +
                              a *    b * sigmaHfromFile[jj * nlat + (i+1)];

                  sigmaP =(1.-a)*(1.-b)* sigmaPfromFile[j  * nlat + i    ] +
                              a *(1.-b)* sigmaPfromFile[jj * nlat + i    ] +
                          (1.-a)*    b * sigmaPfromFile[j  * nlat + (i+1)] +
                              a *    b * sigmaPfromFile[jj * nlat + (i+1)];

                  if(sigmaH < minH) {
                     minH = sigmaH;
                  }
                  if(sigmaH > maxH) {
                     maxH = sigmaH;
                  }
                  if(sigmaP < minP) {
                     minP = sigmaP;
                  }
                  if(sigmaP > maxP) {
                     maxP = sigmaP;
                  }
               }

               // Assign interpolated values to the nodes proper
               nodes[n].parameters[ionosphereParameters::SIGMAP] = sigmaP;
               nodes[n].parameters[ionosphereParameters::SIGMAH] = sigmaH;

               // Antisymmetric tensor epsilon_ijk
               // clang-format off
               static const int epsilon[3][3][3] = {
                  {{0,0, 0}, { 0,0,1}, {0,-1,0}},
                  {{0,0,-1}, { 0,0,0}, {1, 0,0}},
                  {{0,1, 0}, {-1,0,0}, {0, 0,0}}
               };
               // clang-format on

               {
                  Eigen::Vector3d b(nodes[n].x.data());
                  b.normalized();
                  if (nodes[n].x[2] >= 0) {
                     b *= -1;
                  }
                  for (int i = 0; i < 3; i++) {
                     for (int j = 0; j < 3; j++) {
                        nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = sigmaP * (((i == j) ? 1. : 0.) - b[i] * b[j]);
                        for (int k = 0; k < 3; k++) {
                           nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= sigmaH * epsilon[i][j][k] * b[k];
                        }
                     }
                  }
               }
            }

            if(rank==0) {
               cerr << "(IONOSPHERE) external input file read, SigmaH = [" << minH << ".." << maxH << "], SigmaP = [" << minP << ".." << maxP << "]" << endl;
            }


#endif /* IONOSPHERE_EXTERNAL_COUPLING */

         } else {
            // The other (atmospheric precipitation and height-integration-based) models
            // share most of their code

            // Calculate height-integrated conductivities and 3D electron density
            //  TODO: effdt > 0?
            //  (Then, ne += dt*(q - alpha*ne*abs(ne))
            for (uint n = 0; n < nodes.size(); n++) {
               nodes[n].parameters[ionosphereParameters::SIGMAP] = 0;
               nodes[n].parameters[ionosphereParameters::SIGMAH] = 0;
               nodes[n].parameters[ionosphereParameters::SIGMAPARALLEL] = 0;
               std::array<Real, numAtmosphereLevels> electronDensity;

               // Note this loop counts from 1 (std::vector is zero-initialized, so electronDensity[0] = 0)
               for (int h = 1; h < numAtmosphereLevels; h++) {
                  // Calculate production rate
                  Real energy_keV = max(nodes[n].deltaPhi() / 1000., productionMinAccEnergy);

                  Real ne = nodes[n].electronDensity();
                  Real electronTemp = nodes[n].electronTemperature();
                  Real temperature_keV = (physicalconstants::K_B / physicalconstants::CHARGE) / 1000. * electronTemp;
                  if (!(std::isfinite(energy_keV) && std::isfinite(temperature_keV))) {
                     cerr << "(ionosphere) NaN or inf encountered in conductivity calculation: " << endl
                          << "   `-> DeltaPhi     = " << nodes[n].deltaPhi() / 1000. << " keV" << endl
                          << "   `-> energy_keV   = " << energy_keV << endl
                          << "   `-> ne           = " << ne << " m^-3" << endl
                          << "   `-> electronTemp = " << electronTemp << " K" << endl;
                  }
                  Real qref = ne * lookupProductionValue(h, energy_keV, temperature_keV);

                  // Get equilibrium electron density
                  electronDensity[h] = sqrt(qref / recombAlpha);

                  // Calculate conductivities
                  Real halfdx = 1000 * 0.5 * (atmosphere[h].altitude - atmosphere[h - 1].altitude);
                  Real halfCH = halfdx * 0.5 * (atmosphere[h - 1].hallcoeff + atmosphere[h].hallcoeff);
                  Real halfCP = halfdx * 0.5 * (atmosphere[h - 1].pedersencoeff + atmosphere[h].pedersencoeff);
                  Real halfCpara = halfdx * 0.5 * (atmosphere[h - 1].parallelcoeff + atmosphere[h].parallelcoeff);

                  nodes[n].parameters[ionosphereParameters::SIGMAP] += (electronDensity[h] + electronDensity[h - 1]) * halfCP;
                  nodes[n].parameters[ionosphereParameters::SIGMAH] += (electronDensity[h] + electronDensity[h - 1]) * halfCH;
                  nodes[n].parameters[ionosphereParameters::SIGMAPARALLEL] += (electronDensity[h] + electronDensity[h - 1]) * halfCpara;
               }
            }
         }
      }

      // Antisymmetric tensor epsilon_ijk
      // clang-format off
      static const int epsilon[3][3][3] = {
         {{0,0, 0}, { 0,0,1}, {0,-1,0}},
         {{0,0,-1}, { 0,0,0}, {1, 0,0}},
         {{0,1, 0}, {-1,0,0}, {0, 0,0}}
      };
      // clang-format on

      // Pre-transformed F10_7 values
      Real F10_7_p_049 = pow(F10_7, 0.49);
      Real F10_7_p_053 = pow(F10_7, 0.53);

      for (uint n = 0; n < nodes.size(); n++) {

         std::array<Real, 3>& x = nodes[n].x;
         // TODO: Perform coordinate transformation here?

         // Add solar EUV ionization model on top.
         // (This is the calculation based on Moen&Brekke)

         // At restart we have SIGMAP, SIGMAH and SIGMAPARALLEL read in from the restart file already.
         // Note: The Juusola 2025 ionization model has its own UV calculation,
         // which is already included at this point.
         if (!refillTensorAtRestart && ionosphereGrid.ionizationModel != Juusola2025 && ionosphereGrid.ionizationModel != GITMoneWay) {

            // Solar incidence parameter for calculating UV ionisation on the dayside
            Real coschi = x[0] / Ionosphere::innerRadius;
            if (coschi < 0) {
               coschi = 0;
            }

            Real sigmaP_dayside = backgroundIonisation + F10_7_p_049 * (0.34 * coschi + 0.93 * sqrt(coschi));
            Real sigmaH_dayside = backgroundIonisation + F10_7_p_053 * (0.81 * coschi + 0.54 * sqrt(coschi));

            if (ionosphereGrid.ionizationModel != FixedSigma) {
               nodes[n].parameters[ionosphereParameters::SIGMAP] = sqrt(pow(nodes[n].parameters[ionosphereParameters::SIGMAP], 2) + pow(sigmaP_dayside, 2));
               nodes[n].parameters[ionosphereParameters::SIGMAH] = sqrt(pow(nodes[n].parameters[ionosphereParameters::SIGMAH], 2) + pow(sigmaH_dayside, 2));
            }
         }

         // Build conductivity tensor
         Real sigmaP = nodes[n].parameters[ionosphereParameters::SIGMAP];
         Real sigmaH = nodes[n].parameters[ionosphereParameters::SIGMAH];
         Real sigmaParallel = nodes[n].parameters[ionosphereParameters::SIGMAPARALLEL];

         // GUMICS-Style conductivity tensor.
         // Approximate B vector = radial vector
         // SigmaP and SigmaH are both in-plane with the mesh
         // No longitudinal conductivity
         if (Ionosphere::conductivityModel == Ionosphere::GUMICS) {
            std::array<Real, 3> b = {x[0] / Ionosphere::innerRadius, x[1] / Ionosphere::innerRadius, x[2] / Ionosphere::innerRadius};
            if (x[2] >= 0) {
               b[0] *= -1;
               b[1] *= -1;
               b[2] *= -1;
            }

            for (int i = 0; i < 3; i++) {
               for (int j = 0; j < 3; j++) {
                  nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = sigmaP * (((i == j) ? 1. : 0.) - b[i] * b[j]);
                  for (int k = 0; k < 3; k++) {
                     nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= sigmaH * epsilon[i][j][k] * b[k];
                  }
               }
            }
         } else if (Ionosphere::conductivityModel == Ionosphere::Ridley) {

            sigmaParallel = Ionosphere::ridleyParallelConductivity;
            std::array<Real, 3> b = {dipoleField(x[0], x[1], x[2], X, 0, X), dipoleField(x[0], x[1], x[2], Y, 0, Y), dipoleField(x[0], x[1], x[2], Z, 0, Z)};
            Real Bnorm = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
            b[0] /= Bnorm;
            b[1] /= Bnorm;
            b[2] /= Bnorm;

            for (int i = 0; i < 3; i++) {
               for (int j = 0; j < 3; j++) {
                  nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = sigmaP * ((i == j) ? 1. : 0.) + (sigmaParallel - sigmaP) * b[i] * b[j];
                  for (int k = 0; k < 3; k++) {
                     nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= sigmaH * epsilon[i][j][k] * b[k];
                  }
               }
            }
         } else if (Ionosphere::conductivityModel == Ionosphere::Koskinen) {

            std::array<Real, 3> b = {dipoleField(x[0], x[1], x[2], X, 0, X), dipoleField(x[0], x[1], x[2], Y, 0, Y), dipoleField(x[0], x[1], x[2], Z, 0, Z)};
            Real Bnorm = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
            b[0] /= Bnorm;
            b[1] /= Bnorm;
            b[2] /= Bnorm;

            for (int i = 0; i < 3; i++) {
               for (int j = 0; j < 3; j++) {
                  nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] = sigmaP * ((i == j) ? 1. : 0.) + (sigmaParallel - sigmaP) * b[i] * b[j];
                  for (int k = 0; k < 3; k++) {
                     nodes[n].parameters[ionosphereParameters::SIGMA + i * 3 + j] -= sigmaH * epsilon[i][j][k] * b[k];
                  }
               }
            }
         } else {
            cerr << "(ionosphere) Error: Undefined conductivity model " << Ionosphere::conductivityModel << "! Ionospheric Sigma Tensor will be zero." << endl;
         }
      }
   }

   // (Re-)create the subcommunicator for ionosphere-internal communication
   // This needs to be rerun after Vlasov grid load balancing to ensure that
   // ionosphere info is still communicated to the right ranks.
   void SphericalTriGrid::updateIonosphereCommunicator(dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid, fsgrids::technicalspan technical, FieldSolverGrid& fsgrid) {
      phiprof::Timer timer{"ionosphere-updateIonosphereCommunicator"};

      // Check if the current rank contains ionosphere boundary cells.
      isCouplingOutwards = true;
      // for(const auto& cell: mpiGrid.get_cells()) {
      //    if(mpiGrid[cell]->sysBoundaryFlag == sysboundarytype::IONOSPHERE) {
      //       isCouplingOutwards = true;
      //    }
      // }

      // If a previous communicator existed, destroy it.
      if (communicator != MPI_COMM_NULL) {
         MPI_Comm_free(&communicator);
         communicator = MPI_COMM_NULL;
      }

      // Whether or not the current rank is coupling inwards from fsgrid was determined at
      // grid initialization time and does not change during runtime.
      int writingRankInput = 0;
      if (isCouplingInwards || isCouplingOutwards) {
         int size;
         MPI_Comm_split(MPI_COMM_WORLD, 1, fsgrid.getRank(), &communicator);
         MPI_Comm_rank(communicator, &rank);
         MPI_Comm_size(communicator, &size);
         if (rank == 0) {
            writingRankInput = fsgrid.getRank();
         }

      } else {
         MPI_Comm_split(MPI_COMM_WORLD, MPI_UNDEFINED, 0, &communicator); // All other ranks are staying out of the communicator.
         rank = -1;
      }

      // Make sure all tasks know which task on MPI_COMM_WORLD does the writing
      MPI_Allreduce(&writingRankInput, &writingRank, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
   }

   // Calculate upmapped potential at the given coordinates,
   // by tracing down to the ionosphere and interpolating the appropriate element
   Real SphericalTriGrid::interpolateUpmappedPotential(const std::array<Real, 3>& x) {

      if (!this->dipoleField) {
         // Timestep zero => apparently the dipole field is not initialized yet.
         return 0.;
      }
      Real potential = 0;

      // Do we have a stored coupling for these coordinates already?
      #pragma omp critical(coupling)
      {
         if (vlasovGridCoupling.find(x) == vlasovGridCoupling.end()) {

            // If not, create one.
            vlasovGridCoupling[x] = FieldTracing::calculateIonosphereVlasovGridCoupling(x, nodes, Ionosphere::radius);
         }

         const std::array<std::pair<int, Real>, 3>& coupling = vlasovGridCoupling[x];

         for (int i = 0; i < 3; i++) {
            potential += coupling[i].second * nodes[coupling[i].first].parameters[ionosphereParameters::SOLUTION];
         }
      }
      return potential;
   }

   // Transport field-aligned currents down from the simulation cells to the ionosphere
   void SphericalTriGrid::mapDownBoundaryData(fsgrids::perbspan perb, fsgrids::constdperbspan dperb, fsgrids::momentsspan moments, fsgrids::technicalspan technical, FieldSolverGrid& fsgrid) {

      if (!isCouplingInwards && !isCouplingOutwards) {
         return;
      }

      phiprof::Timer timer{"ionosphere-mapDownMagnetosphere"};

      // Create zeroed-out input arrays
      std::vector<double> FACinput(nodes.size());
      std::vector<double> rhoInput(nodes.size());
      std::vector<double> temperatureInput(nodes.size());

      // Map all coupled nodes down into it
      // Tasks that don't have anything to couple to can skip this step.
      if (isCouplingInwards) {
         #pragma omp parallel for
         for (uint n = 0; n < nodes.size(); n++) {

            Real nodeAreaGeometric = 0;

            // Map down FAC based on magnetosphere rotB
            if (nodes[n].xMapped[0] == 0. && nodes[n].xMapped[1] == 0. && nodes[n].xMapped[2] == 0.) {
               // Skip cells that couple nowhere
               continue;
            }

            // Iterate through the elements touching that node
            for (uint e = 0; e < nodes[n].numTouchingElements; e++) {
               // Also sum up touching elements' areas and upmapped areas to compress
               // density and temperature with them
               // TODO: Precalculate this?
               nodeAreaGeometric += elementArea(nodes[n].touchingElements[e]);
            }

            // Divide by 3, as every element will be counted from each of its
            // corners.  Prevent areas from being multiply-counted
            nodeAreaGeometric /= 3.;

            std::array<Real, 3> curlB;
            std::array<fsgrid::FsIndex_t,3> lfsc = getLocalFsGridCellIndexForCoord(fsgrid, nodes[n].xMapped);

            // Local cell
            if(lfsc[0] == -1 || lfsc[1] == -1 || lfsc[2] == -1) {
               continue;
            }
            if (Ionosphere::downmapFACsamplingMode == Ionosphere::Pointwise){
               // Calc curlB, note division by DX one line down
               curlB = interpolateCurlB(
                  perb,
                  dperb,
                  technical,
                  fsgrid,
                  FieldTracing::fieldTracingParameters.reconstructionCoefficientsCache,
                  lfsc[0],lfsc[1],lfsc[2],
                  nodes[n].xMapped
               );
            }
            else if (Ionosphere::downmapFACsamplingMode == Ionosphere::Boxcar27){
               curlB = {0,0,0};
               std::vector<std::array<double, 3>> sample_pts;
               std::vector<double> weights;
               std::vector<std::array<fsgrid::FsIndex_t,3>> lfscs;

               double weightsum = 0.0;
               std::array<double, 3> gridSpacing =  fsgrid.getGridSpacing();
               double h = Ionosphere::downmapSamplingWidth/2.0;
               for (int x = -1; x < 2; ++x){
                  for (int y = -1; y < 2; ++y){
                     for (int z = -1; z < 2; ++z){
                        std::array<double, 3> pt = {nodes[n].xMapped[0] + x*h*gridSpacing[0],
                                              nodes[n].xMapped[1] + y*h*gridSpacing[1],
                                              nodes[n].xMapped[2] + z*h*gridSpacing[2]};
                        std::array<fsgrid::FsIndex_t,3> lfsc_stencil = getLocalFsGridCellIndexForCoord(fsgrid, pt);
                        if(lfsc_stencil[0] == -1 || lfsc_stencil[1] == -1 || lfsc_stencil[2] == -1) {
                           continue;
                        }
                        sample_pts.push_back(pt);
                        lfscs.push_back(lfsc_stencil);
                        weights.push_back(1.0);
                        weightsum+=weights.back();
                     }
                  }
               }
               // extra safety, should be covered anyway before
               if (sample_pts.size()==0){
                  continue;
               }
               for (unsigned int i = 0; i < weights.size(); ++i){
                  std::array<Real, 3> curlB_temp = interpolateCurlB(
                     perb,
                     dperb,
                     technical,
                     fsgrid,
                     FieldTracing::fieldTracingParameters.reconstructionCoefficientsCache,
                     lfscs[i][0],lfscs[i][1],lfscs[i][2],
                     sample_pts[i]
                  );
                  for(int ii = 0; ii<3; ++ii){
                     curlB[ii] += curlB_temp[ii]*weights[i]/weightsum;
                  }
               }
            }
            else{
               cerr << "(IONOSPHERE) Unknown FAC sampling mode \"" << Ionosphere::downmapFACsamplingMode << "\". Aborting." << endl;
               abort();
            }

            // Dot curl(B) with normalized B, scale by ratio of B(ionosphere)/B(upmapped),
            // multiply by geometric area around ionosphere node to obtain current from density
            FACinput[n] =
               nodeAreaGeometric * (nodes[n].parameters[ionosphereParameters::UPMAPPED_BX] * curlB[0] +
                                    nodes[n].parameters[ionosphereParameters::UPMAPPED_BY] * curlB[1] +
                                    nodes[n].parameters[ionosphereParameters::UPMAPPED_BZ] * curlB[2])
               * sqrt((nodes[n].parameters[ionosphereParameters::NODE_BX] * nodes[n].parameters[ionosphereParameters::NODE_BX] +
                       nodes[n].parameters[ionosphereParameters::NODE_BY] * nodes[n].parameters[ionosphereParameters::NODE_BY] +
                       nodes[n].parameters[ionosphereParameters::NODE_BZ] * nodes[n].parameters[ionosphereParameters::NODE_BZ]))
               / ((nodes[n].parameters[ionosphereParameters::UPMAPPED_BX] * nodes[n].parameters[ionosphereParameters::UPMAPPED_BX] +
                   nodes[n].parameters[ionosphereParameters::UPMAPPED_BY] * nodes[n].parameters[ionosphereParameters::UPMAPPED_BY] +
                   nodes[n].parameters[ionosphereParameters::UPMAPPED_BZ] * nodes[n].parameters[ionosphereParameters::UPMAPPED_BZ])
                  * physicalconstants::MU_0 * fsgrid.getGridSpacing()[0]);

            // By definition, a downwards current into the ionosphere has a positive FAC value,
            // as it corresponds to positive divergence of horizontal current in the ionospheric plane.
            // To make sure we match that, flip FAC sign on the southern hemisphere
            if (nodes[n].x[2] < 0) {
               FACinput[n] *= -1;
            }

            std::array<Real, 3> frac = getFractionalFsGridCellForCoord(fsgrid, nodes[n].xMapped);
            for (int c = 0; c < 3; c++) {
               // Shift by half a cell, as we are sampling volume quantities that are logically located at cell centres.
               if (frac[c] < 0.5) {
                  lfsc[c] -= 1;
                  frac[c] += 0.5;
               } else {
                  frac[c] -= 0.5;
               }
            }

            // Linearly interpolate neighbourhood
            const auto stencil = fsgrid.makeStencil(lfsc[0], lfsc[1], lfsc[2]);
            Real couplingSum = 0;
            for (int xoffset : {0, 1}) {
               for (int yoffset : {0, 1}) {
                  for (int zoffset : {0, 1}) {
                     const auto index = stencil.indexFromOffset(xoffset, yoffset, zoffset);

                     Real coupling = (1. - abs(xoffset - frac[0])) * (1. - abs(yoffset - frac[1])) * (1. - abs(zoffset - frac[2]));
                     if (coupling < 0. || coupling > 1.) {
                        cerr << "Ionosphere warning: node << " << n << " has coupling value " << coupling << ", which is outside [0,1] at line " << __LINE__ << "!" << endl;
                     }

                     // Only couple to actual simulation cells
                     if (technical[index].sysBoundaryFlag == sysboundarytype::NOT_SYSBOUNDARY) {
                        couplingSum += coupling;
                     } else {
                        continue;
                     }

                     // Map density, temperature down
                     Real thisCellRho = moments[index].at(fsgrids::RHOQ) / physicalconstants::CHARGE;
                     rhoInput[n] += coupling * thisCellRho;
                     temperatureInput[n] += coupling * 1. / 3. * (moments[index][fsgrids::P_11] + moments[index][fsgrids::P_22] + moments[index][fsgrids::P_33]) / (thisCellRho * physicalconstants::K_B * ion_electron_T_ratio);
                  }
               }
            }

            // The coupling values *would* have summed to 1 in free and open space, but since we are close to the inner
            // boundary, some cells were skipped, as they are in the sysbondary. Renormalize values by dividing by the
            // couplingSum.
            if (couplingSum > 0) {
               rhoInput[n] /= couplingSum;
               temperatureInput[n] /= couplingSum;
            }
         }
      }

      // Allreduce on the ionosphere communicator
      std::vector<double> FACsum(nodes.size());
      std::vector<double> rhoSum(nodes.size());
      std::vector<double> temperatureSum(nodes.size());
      MPI_Allreduce(&FACinput[0], &FACsum[0], nodes.size(), MPI_DOUBLE, MPI_SUM, communicator);
      MPI_Allreduce(&rhoInput[0], &rhoSum[0], nodes.size(), MPI_DOUBLE, MPI_SUM, communicator);
      // TODO: Does it make sense to SUM the temperatures?
      MPI_Allreduce(&temperatureInput[0], &temperatureSum[0], nodes.size(), MPI_DOUBLE, MPI_SUM, communicator);

      for (uint n = 0; n < nodes.size(); n++) {

         // Adjust densities by the loss-cone filling factor.
         // This is an empirical smooothstep function that artificially reduces
         // downmapped density below auroral latitudes.
         Real theta = acos(nodes[n].x[2] / sqrt(nodes[n].x[0] * nodes[n].x[0] + nodes[n].x[1] * nodes[n].x[1] + nodes[n].x[2] * nodes[n].x[2])); // Latitude
         if (theta > M_PI / 2.) {
            theta = M_PI - theta;
         }
         // Smoothstep with an edge at about 67 deg.
         Real Chi0 = 0.01 + 0.99 * .5 * (1 + tanh((23. - theta * (180. / M_PI)) / 6));

         if (rhoSum[n] == 0 || temperatureSum[n] == 0) {
            // Node couples nowhere. Assume some default values.
            nodes[n].parameters[ionosphereParameters::SOURCE] = 0;

            nodes[n].parameters[ionosphereParameters::RHON] = Ionosphere::unmappedNodeRho * Chi0;
            nodes[n].parameters[ionosphereParameters::TEMPERATURE] = Ionosphere::unmappedNodeTe;
         } else {
            // Store as the node's parameter values.
            if (Ionosphere::couplingTimescale == 0) {
               // Immediate coupling
               nodes[n].parameters[ionosphereParameters::SOURCE] = FACsum[n];
               nodes[n].parameters[ionosphereParameters::RHON] = rhoSum[n] * Chi0;
               nodes[n].parameters[ionosphereParameters::TEMPERATURE] = temperatureSum[n];
            } else {

               // Slow coupling with a given timescale.
               // See https://en.wikipedia.org/wiki/Exponential_smoothing#Time_constant
               // P::dt valid for shorter coupling periods or Ionosphere::couplingInterval == 0 meaning every step
               Real timeInterval = Parameters::dt;
               if (Ionosphere::couplingInterval > Parameters::dt) {
                  timeInterval = Ionosphere::couplingInterval;
               }
               Real a = 1. - exp(-timeInterval / Ionosphere::couplingTimescale);
               if (a > 1) {
                  a = 1.;
               }

               nodes[n].parameters[ionosphereParameters::SOURCE] = (1. - a) * nodes[n].parameters[ionosphereParameters::SOURCE] + a * FACsum[n];
               nodes[n].parameters[ionosphereParameters::RHON] = (1. - a) * nodes[n].parameters[ionosphereParameters::RHON] + a * rhoSum[n] * Chi0;
               nodes[n].parameters[ionosphereParameters::TEMPERATURE] = (1. - a) * nodes[n].parameters[ionosphereParameters::TEMPERATURE] + a * temperatureSum[n];
            }
         }
      }

      // Make sure FACs are balanced, so that the potential doesn't start to drift
      offset_FAC();
   }

   // Calculate grad(T) for a element basis function that is zero at corners a and b,
   // and unity at corner c
   std::array<Real, 3> SphericalTriGrid::computeGradT(const std::array<Real, 3>& a, const std::array<Real, 3>& b, const std::array<Real, 3>& c) {

      Vec3d av(a[0], a[1], a[2]);
      Vec3d bv(b[0], b[1], b[2]);
      Vec3d cv(c[0], c[1], c[2]);

      Vec3d z = cross_product(bv - cv, av - cv);

      Vec3d result = cross_product(z, bv - av) / dot_product(z, cross_product(av, bv) + cross_product(cv, av - bv));

      return std::array<Real, 3>{result[0], result[1], result[2]};
   }

   // Calculate the average sigma tensor of an element by averaging over the three nodes it touches
   std::array<Real, 9> SphericalTriGrid::sigmaAverage(uint elementIndex) {

      std::array<Real, 9> retval{0, 0, 0, 0, 0, 0, 0, 0, 0};

      for (int corner = 0; corner < 3; corner++) {
         Node& n = nodes[elements[elementIndex].corners[corner]];
         for (int i = 0; i < 9; i++) {
            retval[i] += n.parameters[ionosphereParameters::SIGMA + i] / 3.;
         }
      }

      return retval;
   }

   // calculate integral( grd(Ti) Sigma grad(Tj) ) over the area of the given element
   // The i and j parameters enumerate the piecewise linear element basis function
   Real SphericalTriGrid::elementIntegral(uint elementIndex, int i, int j, bool transpose) {

      Element& e = elements[elementIndex];
      const std::array<Real, 3>& c1 = nodes[e.corners[0]].x;
      const std::array<Real, 3>& c2 = nodes[e.corners[1]].x;
      const std::array<Real, 3>& c3 = nodes[e.corners[2]].x;

      std::array<Real, 3> Ti, Tj;
      switch (i) {
      case 0:
         Ti = computeGradT(c2, c3, c1);
         break;
      case 1:
         Ti = computeGradT(c1, c3, c2);
         break;
      case 2:
      default:
         Ti = computeGradT(c1, c2, c3);
         break;
      }
      switch (j) {
      case 0:
         Tj = computeGradT(c2, c3, c1);
         break;
      case 1:
         Tj = computeGradT(c1, c3, c2);
         break;
      case 2:
      default:
         Tj = computeGradT(c1, c2, c3);
         break;
      }

      std::array<Real, 9> sigma = sigmaAverage(elementIndex);

      Real retval = 0;
      if (transpose) {
         for (int n = 0; n < 3; n++) {
            for (int m = 0; m < 3; m++) {
               retval += Ti[m] * sigma[3 * n + m] * Tj[n];
            }
         }
      } else {
         for (int n = 0; n < 3; n++) {
            for (int m = 0; m < 3; m++) {
               retval += Ti[n] * sigma[3 * n + m] * Tj[m];
            }
         }
      }

      return retval * elementArea(elementIndex);
   }

   // Add matrix value for the solver, linking two nodes.
   void SphericalTriGrid::addMatrixDependency(uint node1, uint node2, Real coeff, bool transposed) {

      // No need to bother with zero coupling
      if (coeff == 0) {
         return;
      }

      // Special case handling for Gauge fixing. Gauge-fixed nodes only couple to themselves.
      if (ionosphereGrid.gaugeFixing == Pole) {
         if ((!transposed && node1 == 0) || (transposed && node2 == 0)) {
            if (node1 == node2) {
               coeff = 1;
            } else {
               return;
            }
         }
      } else if (ionosphereGrid.gaugeFixing == Equator) {
         // note that the second term in the first and second line involve different nodes!
         if ((!transposed && fabs(nodes[node1].x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0)) ||
              (transposed && fabs(nodes[node2].x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0))) {
            if (node1 == node2) {
               coeff = 1;
            } else {
               return;
            }
         }
      }

      Node& n = nodes[node1];
      // First check if the dependency already exists
      for (uint i = 0; i < n.numDepNodes; i++) {
         if (n.dependingNodes[i] == node2) {

            // Yup, found it, let's simply add the coefficient.
            if (transposed) {
               n.transposedCoeffs[i] += coeff;
            } else {
               n.dependingCoeffs[i] += coeff;
            }
            return;
         }
      }

      // Not found, let's add it.
      if (n.numDepNodes >= MAX_DEPENDING_NODES - 1) {
         // This shouldn't happen (but did in tests!)
         cerr << "(ionosphere) Node " << node1 << " already has " << MAX_DEPENDING_NODES << " depending nodes:" << endl;
         cerr << "     [ ";
         for (int i = 0; i < MAX_DEPENDING_NODES; i++) {
            cerr << n.dependingNodes[i] << ", ";
         }
         cerr << " ]." << endl;

         std::set<uint> neighbourNodes;
         for (uint e = 0; e < nodes[node1].numTouchingElements; e++) {
            Element& E = elements[nodes[node1].touchingElements[e]];
            for (int c = 0; c < 3; c++) {
               neighbourNodes.emplace(E.corners[c]);
            }
         }
         cerr << "    (it has " << nodes[node1].numTouchingElements << " neighbour elements and " << neighbourNodes.size() - 1 << " direct neighbour nodes:" << endl << "    [ ";
         for (auto& n : neighbourNodes) {
            if (n != node1) {
               cerr << n << ", ";
            }
         }
         cerr << "])." << endl;
         return;
      }
      n.dependingNodes[n.numDepNodes] = node2;
      if (transposed) {
         n.dependingCoeffs[n.numDepNodes] = 0;
         n.transposedCoeffs[n.numDepNodes] = coeff;
      } else {
         n.dependingCoeffs[n.numDepNodes] = coeff;
         n.transposedCoeffs[n.numDepNodes] = 0;
      }
      n.numDepNodes++;
   }

   // Add solver matrix dependencies for the neighbouring nodes
   void SphericalTriGrid::addAllMatrixDependencies(uint nodeIndex) {

      nodes[nodeIndex].numDepNodes = 1;

      // Add selfcoupling dependency already, to guarantee that it sits at index 0
      nodes[nodeIndex].dependingNodes[0] = nodeIndex;
      nodes[nodeIndex].dependingCoeffs[0] = 0;
      nodes[nodeIndex].transposedCoeffs[0] = 0;

      for (uint t = 0; t < nodes[nodeIndex].numTouchingElements; t++) {
         int j0 = -1;
         Element& e = elements[nodes[nodeIndex].touchingElements[t]];

         // Find the corner this node is touching
         for (int c = 0; c < 3; c++) {
            if (e.corners[c] == nodeIndex) {
               j0 = c;
            }
         }

         // Special case: we are touching the middle of an edge
         if (j0 == -1) {
            // This is not implemented. Instead, refinement interfaces are stitched, so these kinds
            // of T-junctions never appear.
         } else {

            // Normal case.
            for (int c = 0; c < 3; c++) {
               uint neigh = e.corners[c];
               addMatrixDependency(nodeIndex, neigh, elementIntegral(nodes[nodeIndex].touchingElements[t], j0, c));
               addMatrixDependency(nodeIndex, neigh, elementIntegral(nodes[nodeIndex].touchingElements[t], j0, c, true), true);
            }
         }
      }
   }

   // Make sure refinement interfaces are properly "stitched", and that there are no
   // nodes remaining on t-junctions. This is done by splitting the bigger neighbour:
   //
   //      A---------------C         A---------------C
   //     / \             /         / \  resized .-'/
   //    /   \           /         /   \      .-'  /
   //   /     \         /         /     \  .-'    /
   //  o-------n       /    ==>  o-------n' new  /.  <- potential other node to update next?
   //   \     / \     /           \     / \     /  .
   //    \   /   \   /             \   /   \   /    .
   //     \ /     \ /               \ /     \ /      .
   //      o-------B                 o-------B . . .  .
   void SphericalTriGrid::stitchRefinementInterfaces() {

      for (uint n = 0; n < nodes.size(); n++) {

         for (uint t = 0; t < nodes[n].numTouchingElements; t++) {
            Element& e = elements[nodes[n].touchingElements[t]];
            int j0 = -1;

            // Find the corner this node is touching
            for (int c = 0; c < 3; c++) {
               if (e.corners[c] == n) {
                  j0 = c;
               }
            }

            if (j0 != -1) {
               // Normal element corner
               continue;
            }

            // Not a corner of this element => Split element

            // Find the corners of this element that we are collinear with
            uint A = 0, B = 0, C = 0;
            Real bestColinearity = 0;
            for (int c = 0; c < 3; c++) {
               Node& a = nodes[e.corners[c]];
               Node& b = nodes[e.corners[(c + 1) % 3]];
               Vec3d ab(b.x[0] - a.x[0], b.x[1] - a.x[1], b.x[2] - a.x[2]);
               Vec3d an(nodes[n].x[0] - a.x[0], nodes[n].x[1] - a.x[1], nodes[n].x[2] - a.x[2]);

               Real dotproduct = dot_product(normalize_vector(ab), normalize_vector(an));
               if (dotproduct > 0.9 && dotproduct > bestColinearity) {
                  A = e.corners[c];
                  B = e.corners[(c + 1) % 3];
                  C = e.corners[(c + 2) % 3];
                  bestColinearity = dotproduct;
               }
            }

            if (bestColinearity == 0) {
               cerr << "(ionosphere) Stitiching refinement boundaries failed: Element " << nodes[n].touchingElements[t] << " does not contain node " << n << " as a corner, yet matching edge not found." << endl;
               continue;
            }

            // We form two elements: AnC and nBC from the old element ABC
            if (A == n || B == n || C == n) {
               cerr << "(ionosphere) ERROR: Trying to split an element at a node that is already it's corner" << endl;
            }

            // Real oldArea = elementArea(nodes[n].touchingElements[t]);
            //  Old element modified
            e.corners = {A, n, C};
            // Real newArea1 = elementArea(nodes[n].touchingElements[t]);
            //  New element
            Element newElement;
            newElement.corners = {n, B, C};

            uint ne = elements.size();
            elements.push_back(newElement);
            // Real newArea2 = elementArea(ne);

            // Fix touching element lists:
            // Far corner touches both elements
            nodes[C].touchingElements[nodes[C].numTouchingElements++] = ne;
            if (nodes[C].numTouchingElements > MAX_TOUCHING_ELEMENTS) {
               cerr << "(ionosphere) ERROR: node " << C << "'s numTouchingElements (" << nodes[C].numTouchingElements << ") exceeds MAX_TOUCHING_ELEMENTS (= " << MAX_TOUCHING_ELEMENTS << ")" << endl;
            }

            // Our own node too.
            nodes[n].touchingElements[nodes[n].numTouchingElements++] = ne;
            if (nodes[n].numTouchingElements > MAX_TOUCHING_ELEMENTS) {
               cerr << "(ionosphere) ERROR: node " << n << "'s numTouchingElements [" << nodes[n].numTouchingElements << "] exceeds MAX_TOUCHING_ELEMENTS (= " << MAX_TOUCHING_ELEMENTS << ")" << endl;
            }

            // One node has been shifted to the other element. Find the old one and change it.
            Node& neighbour = nodes[B];
            for (uint i = 0; i < neighbour.numTouchingElements; i++) {
               if (neighbour.touchingElements[i] == nodes[n].touchingElements[t]) {
                  neighbour.touchingElements[i] = ne;
                  continue;
               }

               // Also it's neighbour element nodes might now need their element information updated, if they sit on the B-C line
               Vec3d bc(nodes[C].x[0] - nodes[B].x[0], nodes[C].x[1] - nodes[B].x[1], nodes[C].x[2] - nodes[B].x[2]);
               for (int c = 0; c < 3; c++) {
                  uint nn = elements[neighbour.touchingElements[i]].corners[c];
                  if (nn == A || nn == B || nn == C || nn == n) {
                     // Skip our own nodes
                     continue;
                  }

                  Vec3d bn(nodes[nn].x[0] - nodes[B].x[0], nodes[nn].x[1] - nodes[B].x[1], nodes[nn].x[2] - nodes[B].x[2]);
                  if (dot_product(normalize_vector(bc), normalize_vector(bn)) > 0.9) {
                     for (uint j = 0; j < nodes[nn].numTouchingElements; j++) {
                        if (nodes[nn].touchingElements[j] == nodes[n].touchingElements[t]) {
                           nodes[nn].touchingElements[j] = ne;
                           continue;
                        }
                     }
                  }
               }

               // TODO: What about cases where we refine more than one level at once?
            }
         }
      }
   }

   // Initialize the CG sover by assigning matrix dependency weights
   void SphericalTriGrid::initSolver(bool zeroOut) {

      phiprof::Timer timer{"ionosphere-initSolver"};
      // Zero out parameters
      if (zeroOut) {
         for (uint n = 0; n < nodes.size(); n++) {
            for (uint p = ionosphereParameters::SOLUTION; p < ionosphereParameters::N_IONOSPHERE_PARAMETERS; p++) {
               Node& N = nodes[n];
               N.parameters[p] = 0;
            }
         }
      } else {
         // Only zero the gradient states
         Real potentialSum = 0;
         for (uint n = 0; n < nodes.size(); n++) {
            Node& N = nodes[n];
            potentialSum += N.parameters[ionosphereParameters::SOLUTION];
            for (uint p = ionosphereParameters::ZPARAM; p < ionosphereParameters::N_IONOSPHERE_PARAMETERS; p++) {
               N.parameters[p] = 0;
            }
         }

         potentialSum /= nodes.size();
         // One option for gauge fixing:
         // Make sure the potential is symmetric around 0 (to prevent it from drifting)
         // for(uint n=0; n<nodes.size(); n++) {
         //   Node& N=nodes[n];
         //   N.parameters[ionosphereParameters::SOLUTION] -= potentialSum;
         //}
      }

      #pragma omp parallel for
      for (uint n = 0; n < nodes.size(); n++) {
         addAllMatrixDependencies(n);
      }

      // cerr << "(ionosphere) Solver dependency matrix: " << endl;
      // for(uint n=0; n<nodes.size(); n++) {
      //    for(uint m=0; m<nodes.size(); m++) {

      //      Real val=0;
      //      for(int d=0; d<nodes[n].numDepNodes; d++) {
      //        if(nodes[n].dependingNodes[d] == m) {
      //          val=nodes[n].dependingCoeffs[d];
      //        }
      //      }

      //      cerr << val << "\t";
      //   }
      //   cerr << endl;
      //}
   }

   // Evaluate a nodes' neighbour parameter, averaged through the coupling
   // matrix
   //
   // -> "A times parameter"
   iSolverReal SphericalTriGrid::Atimes(uint nodeIndex, int parameter, bool transpose) {
      iSolverReal retval = 0;
      Node& n = nodes[nodeIndex];

      if (transpose) {
         for (uint i = 0; i < n.numDepNodes; i++) {
            retval += nodes[n.dependingNodes[i]].parameters[parameter] * n.transposedCoeffs[i];
         }
      } else {
         for (uint i = 0; i < n.numDepNodes; i++) {
            retval += nodes[n.dependingNodes[i]].parameters[parameter] * n.dependingCoeffs[i];
         }
      }

      return retval;
   }

   // Evaluate a nodes' own parameter value
   // (If preconditioning is used, this is already adjusted for self-coupling)
   Real SphericalTriGrid::Asolve(uint nodeIndex, int parameter, bool transpose) {

      Node& n = nodes[nodeIndex];

      if (Ionosphere::solverPreconditioning) {
         // Find this nodes' selfcoupling coefficient
         if (transpose) {
            return n.parameters[parameter] / n.transposedCoeffs[0];
         } else {
            return n.parameters[parameter] / n.dependingCoeffs[0];
         }
      } else {
         return n.parameters[parameter];
      }
   }

   // Solve the ionosphere potential using a conjugate gradient solver
   void SphericalTriGrid::solve(int& nIterations, int& nRestarts, Real& residual, Real& minPotentialN, Real& maxPotentialN, Real& minPotentialS, Real& maxPotentialS) {

      // Simulations without an ionosphere don't need to bother about this.
      if (nodes.size() == 0) {
         nIterations = 0;
         nRestarts = 0;
         residual = 0.;
         minPotentialN = maxPotentialN = minPotentialS = maxPotentialS = 0.;
         return;
      }

      // Ranks that don't participate in ionosphere solving skip this function outright
      if (!isCouplingInwards && !isCouplingOutwards) {
         return;
      }

      phiprof::Timer timer{"ionosphere-solve"};

      initSolver(false);

      nIterations = 0;
      nRestarts = 0;

      for (uint n = 0; n < nodes.size(); n++) {

         SphericalTriGrid::Node& N = ionosphereGrid.nodes[n];

         if (fabs(N.x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0)) {
            N.parameters[ionosphereParameters::SOLUTION] = 0;
         }
      }

      if(Ionosphere::useEigenSolver) {
         // BiCGSTAB solver from Eigen
         Eigen::SparseMatrix<Real> potentialSolverMatrix(nodes.size(), nodes.size());
         Eigen::VectorXd vRightHand(nodes.size()), vPhi(nodes.size());
         const double zPin = Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0);

         for (uint n = 0; n < nodes.size(); n++) {
            for (uint m = 0; m < nodes[n].numDepNodes; m++) {
               potentialSolverMatrix.insert(n, nodes[n].dependingNodes[m]) = nodes[n].dependingCoeffs[m];
            }
            // Row already pinned in addMatrixDependency; nonzero RHS would pin to SOURCE/diag, not 0.
            const bool pinned = gaugeFixing == Equator && fabs(nodes[n].x[2]) < zPin;
            vRightHand[n] = pinned ? 0. : nodes[n].parameters[ionosphereParameters::SOURCE];
         }

         potentialSolverMatrix.makeCompressed();

         Eigen::BiCGSTAB<Eigen::SparseMatrix<Real>> solver;

         solver.compute(potentialSolverMatrix);

         vPhi = solver.solve(vRightHand);

         for (uint n = 0; n < nodes.size(); n++) {
            nodes[n].parameters[ionosphereParameters::SOLUTION] = vPhi[n];
         }

         nIterations = solver.iterations();

         residual = solver.error();

         for (uint n = 0; n < nodes.size(); n++) {

            Node& N = nodes[n];

            if (N.x[2] >= 0) {
               if (N.parameters.at(ionosphereParameters::SOLUTION) < minPotentialN) {
                  minPotentialN = N.parameters.at(ionosphereParameters::SOLUTION);
               }
               if (N.parameters.at(ionosphereParameters::SOLUTION) > maxPotentialN) {
                  maxPotentialN = N.parameters.at(ionosphereParameters::SOLUTION);
               }
            } else {
               if (N.parameters.at(ionosphereParameters::SOLUTION) < minPotentialS) {
                  minPotentialS = N.parameters.at(ionosphereParameters::SOLUTION);
               }
               if (N.parameters.at(ionosphereParameters::SOLUTION) > maxPotentialS) {
                  maxPotentialS = N.parameters.at(ionosphereParameters::SOLUTION);
               }
            }
         }
      } else {
         // Our own BiCG implementation in solveInternal, like in GUMICS' implementation.
         do {
            solveInternal(nIterations, nRestarts, residual, minPotentialN, maxPotentialN, minPotentialS, maxPotentialS);
            if(Ionosphere::solverToggleMinimumResidualVariant) {
               Ionosphere::solverUseMinimumResidualVariant = !Ionosphere::solverUseMinimumResidualVariant;
            }
         } while (residual > Ionosphere::solverRelativeL2ConvergenceThreshold && nIterations < Ionosphere::solverMaxIterations);
      }
   }

   void SphericalTriGrid::solveInternal(int& iteration, int& nRestarts, Real& minerr, Real& minPotentialN, Real& maxPotentialN, Real& minPotentialS, Real& maxPotentialS) {
      std::vector<iSolverReal> effectiveSource(nodes.size());

      // for loop reduction variables, declared before omp parallel region
      iSolverReal akden;
      iSolverReal bknum;
      iSolverReal potentialInt;
      iSolverReal sourcenorm;
      iSolverReal residualnorm;
      minPotentialN = minPotentialS = std::numeric_limits<iSolverReal>::max();
      maxPotentialN = maxPotentialS = std::numeric_limits<iSolverReal>::lowest();
#ifdef IONOSPHERE_SORTED_SUMS
      std::multiset<iSolverReal> set_neg, set_pos;
#endif

#ifdef IONOSPHERE_SORTED_SUMS
      #pragma omp parallel shared(akden, bknum, potentialInt, sourcenorm, residualnorm, effectiveSource, minPotentialN, maxPotentialN, minPotentialS, maxPotentialS, set_neg, set_pos)
#else
      #pragma omp parallel shared(akden, bknum, potentialInt, sourcenorm, residualnorm, effectiveSource, minPotentialN, maxPotentialN, minPotentialS, maxPotentialS)
#endif
      {

         // thread variables, initialised here
         iSolverReal err = 0;
         iSolverReal thread_minerr = std::numeric_limits<iSolverReal>::max();
         int thread_iteration = iteration;
         int thread_nRestarts = nRestarts;
#ifdef IONOSPHERE_SORTED_SUMS
         std::multiset<iSolverReal> thread_set_neg, thread_set_pos;
#endif

         iSolverReal bkden = 1;
         int failcount = 0;
         int counter = 0;

         #pragma omp single
         { sourcenorm = 0; }
         // Calculate sourcenorm and initial residual estimate
#ifdef IONOSPHERE_SORTED_SUMS
         #pragma omp for
#else
         #pragma omp for reduction(+ : sourcenorm)
#endif
         for (uint n = 0; n < nodes.size(); n++) {
            Node& N = nodes[n];
            // Set gauge-pinned nodes to their fixed potential
            // if(ionosphereGrid.gaugeFixing == Pole && n == 0) {
            //   effectiveSource[n] = 0;
            //} else if(ionosphereGrid.gaugeFixing == Equator && fabs(N.x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0)) {
            //   effectiveSource[n] = 0;
            //}  else {
            iSolverReal source = N.parameters[ionosphereParameters::SOURCE];
            effectiveSource[n] = source;
            //}
            if (source != 0) {
#ifdef IONOSPHERE_SORTED_SUMS
               thread_set_pos.insert(source * source);
#else
               sourcenorm += source * source;
#endif
            }
            N.parameters.at(ionosphereParameters::RESIDUAL) = source - Atimes(n, ionosphereParameters::SOLUTION);
            N.parameters.at(ionosphereParameters::BEST_SOLUTION) = N.parameters.at(ionosphereParameters::SOLUTION);
            if (Ionosphere::solverUseMinimumResidualVariant) {
               N.parameters.at(ionosphereParameters::RRESIDUAL) = Atimes(n, ionosphereParameters::RESIDUAL, false);
            } else {
               N.parameters.at(ionosphereParameters::RRESIDUAL) = N.parameters.at(ionosphereParameters::RESIDUAL);
            }
         }
#ifdef IONOSPHERE_SORTED_SUMS
         #pragma omp critical
         { set_pos.insert(thread_set_pos.begin(), thread_set_pos.end()); }
#endif
         #pragma omp barrier
         #pragma omp single
         {
#ifdef IONOSPHERE_SORTED_SUMS
            for (auto it = set_pos.crbegin(); it != set_pos.crend(); it++) {
               sourcenorm += *it;
            }
#endif
            sourcenorm = sqrt(sourcenorm);
         }
         bool skipSolve = false;
         // Abort if there is nothing to solve.
         if (sourcenorm == 0) {
            skipSolve = true;
         }

         #pragma omp for
         for (uint n = 0; n < nodes.size(); n++) {
            Node& N = nodes[n];
            N.parameters.at(ionosphereParameters::ZPARAM) = Asolve(n, ionosphereParameters::RESIDUAL, false);
         }

         while (!skipSolve && thread_iteration < Ionosphere::solverMaxIterations) {
            thread_iteration++;
            counter++;

            #pragma omp for
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               N.parameters[ionosphereParameters::ZZPARAM] = Asolve(n, ionosphereParameters::RRESIDUAL, true);
            }

            // Calculate bk and gradient vector p
            #pragma omp single
            {
               bknum = 0;
#ifdef IONOSPHERE_SORTED_SUMS
               set_pos.clear();
               set_neg.clear();
#endif
            }
#ifdef IONOSPHERE_SORTED_SUMS
            thread_set_pos.clear();
            thread_set_neg.clear();
            #pragma omp for
#else
            #pragma omp for reduction(+ : bknum)
#endif
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               const iSolverReal incr = N.parameters[ionosphereParameters::ZPARAM] * N.parameters[ionosphereParameters::RRESIDUAL];
#ifdef IONOSPHERE_SORTED_SUMS
               if (incr < 0) {
                  thread_set_neg.insert(incr);
               }
               if (incr > 0) {
                  thread_set_pos.insert(incr);
               }
#else
               bknum += incr;
#endif
            }

#ifdef IONOSPHERE_SORTED_SUMS
            #pragma omp critical
            {
               set_neg.insert(thread_set_neg.begin(), thread_set_neg.end());
               set_pos.insert(thread_set_pos.begin(), thread_set_pos.end());
            }
            #pragma omp barrier
            #pragma omp single
            {
               iSolverReal bknum_pos = 0;
               iSolverReal bknum_neg = 0;
               for (auto it = set_neg.cbegin(); it != set_neg.cend(); it++) {
                  bknum_neg += *it;
               }
               for (auto it = set_pos.crbegin(); it != set_pos.crend(); it++) {
                  bknum_pos += *it;
               }
               bknum = bknum_neg + bknum_pos;
            }
#endif

            if (counter == 1) {
               // Just use the gradient vector as-is, starting from the best known solution
               #pragma omp for
               for (uint n = 0; n < nodes.size(); n++) {
                  Node& N = nodes[n];
                  N.parameters[ionosphereParameters::PPARAM] = N.parameters[ionosphereParameters::ZPARAM];
                  N.parameters[ionosphereParameters::PPPARAM] = N.parameters[ionosphereParameters::ZZPARAM];
               }
            } else {
               // Perform gram-smith orthogonalization to get conjugate gradient
               iSolverReal bk = bknum / bkden;
               #pragma omp for
               for (uint n = 0; n < nodes.size(); n++) {
                  Node& N = nodes[n];
                  N.parameters[ionosphereParameters::PPARAM] *= bk;
                  N.parameters[ionosphereParameters::PPARAM] += N.parameters[ionosphereParameters::ZPARAM];
                  N.parameters[ionosphereParameters::PPPARAM] *= bk;
                  N.parameters[ionosphereParameters::PPPARAM] += N.parameters[ionosphereParameters::ZZPARAM];
               }
            }
            bkden = bknum;
            if (bkden == 0) {
               bkden = 1;
            }

            // Calculate ak, new solution and new residual
            #pragma omp single
            {
               akden = 0;
#ifdef IONOSPHERE_SORTED_SUMS
               set_neg.clear();
               set_pos.clear();
#endif
            }
#ifdef IONOSPHERE_SORTED_SUMS
            thread_set_neg.clear();
            thread_set_pos.clear();
            #pragma omp for
#else
            #pragma omp for reduction(+ : akden)
#endif
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               iSolverReal zparam = Atimes(n, ionosphereParameters::PPARAM, false);
               N.parameters[ionosphereParameters::ZPARAM] = zparam;
               iSolverReal incr = zparam * N.parameters[ionosphereParameters::PPPARAM];
#ifdef IONOSPHERE_SORTED_SUMS
               if (incr < 0) {
                  thread_set_neg.insert(incr);
               }
               if (incr > 0) {
                  thread_set_pos.insert(incr);
               }
#else
               akden += incr;
#endif
               N.parameters[ionosphereParameters::ZZPARAM] = Atimes(n, ionosphereParameters::PPPARAM, true);
            }
#ifdef IONOSPHERE_SORTED_SUMS
            #pragma omp critical
            {
               set_neg.insert(thread_set_neg.begin(), thread_set_neg.end());
               set_pos.insert(thread_set_pos.begin(), thread_set_pos.end());
            }
            #pragma omp barrier
            #pragma omp single
            {
               iSolverReal akden_pos = 0;
               iSolverReal akden_neg = 0;
               for (auto it = set_neg.cbegin(); it != set_neg.cend(); it++) {
                  akden_neg += *it;
               }
               for (auto it = set_pos.crbegin(); it != set_pos.crend(); it++) {
                  akden_pos += *it;
               }
               akden = akden_neg + akden_pos;
            }
#endif
            iSolverReal ak = bknum / akden;

            #pragma omp for
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               N.parameters[ionosphereParameters::SOLUTION] += ak * N.parameters[ionosphereParameters::PPARAM];
               if (ionosphereGrid.gaugeFixing == Pole && n == 0) {
                  N.parameters[ionosphereParameters::SOLUTION] = 0;
               } else if (ionosphereGrid.gaugeFixing == Equator && fabs(N.x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0)) {
                  N.parameters[ionosphereParameters::SOLUTION] = 0;
               }
            }

            // Rebalance the potential by calculating its area integral
            if (ionosphereGrid.gaugeFixing == Integral) {
               #pragma omp single
               { potentialInt = 0; }
               #pragma omp for reduction(+ : potentialInt)
               for (uint e = 0; e < elements.size(); e++) {
                  Real area = elementArea(e);
                  Real effPotential = 0;
                  for (int c = 0; c < 3; c++) {
                     effPotential += nodes[elements[e].corners[c]].parameters[ionosphereParameters::SOLUTION];
                  }

                  potentialInt += effPotential * area;
               }
               // Calculate average potential on the sphere
               #pragma omp single
               { potentialInt /= 4. * M_PI * Ionosphere::innerRadius * Ionosphere::innerRadius; }

               // Offset potentials to make it zero
               #pragma omp for
               for (uint n = 0; n < nodes.size(); n++) {
                  Node& N = nodes[n];
                  N.parameters[ionosphereParameters::SOLUTION] -= potentialInt;
               }
            }

            #pragma omp single
            {
               residualnorm = 0;
#ifdef IONOSPHERE_SORTED_SUMS
               set_pos.clear();
#endif
            }
#ifdef IONOSPHERE_SORTED_SUMS
            thread_set_pos.clear();
            #pragma omp for
#else
            #pragma omp for reduction(+ : residualnorm)
#endif
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               // Calculate residual of the new solution. The faster way to do this would be
               //
               // iSolverReal newresid = N.parameters[ionosphereParameters::RESIDUAL] - ak * N.parameters[ionosphereParameters::ZPARAM];
               // and
               // N.parameters[ionosphereParameters::RRESIDUAL] -= ak * N.parameters[ionosphereParameters::ZZPARAM];
               //
               // but doing so leads to numerical inaccuracy due to roundoff errors
               // when iteration counts are high (because, for example, mesh node count is high and the matrix condition is bad).
               // See https://en.wikipedia.org/wiki/Conjugate_gradient_method#Explicit_residual_calculation
               iSolverReal newresid = effectiveSource[n] - Atimes(n, ionosphereParameters::SOLUTION);
               if ((ionosphereGrid.gaugeFixing == Pole && n == 0) || (ionosphereGrid.gaugeFixing == Equator && fabs(N.x[2]) < Ionosphere::innerRadius * sin(Ionosphere::shieldingLatitude * M_PI / 180.0))) {
                  // Don't calculate residual for gauge-pinned nodes
                  N.parameters[ionosphereParameters::RESIDUAL] = 0;
                  N.parameters[ionosphereParameters::RRESIDUAL] = 0;
               } else {
                  N.parameters[ionosphereParameters::RESIDUAL] = newresid;
                  N.parameters[ionosphereParameters::RRESIDUAL] = effectiveSource[n] - Atimes(n, ionosphereParameters::SOLUTION, true);
#ifdef IONOSPHERE_SORTED_SUMS
                  thread_set_pos.insert(newresid * newresid);
#else
                  residualnorm += newresid * newresid;
#endif
               }
            }

#ifdef IONOSPHERE_SORTED_SUMS
            #pragma omp critical
            { set_pos.insert(thread_set_pos.begin(), thread_set_pos.end()); }
            #pragma omp barrier
            #pragma omp single
            {
               for (auto it = set_pos.crbegin(); it != set_pos.crend(); it++) {
                  residualnorm += *it;
               }
            }
#endif

            #pragma omp for
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes[n];
               N.parameters[ionosphereParameters::ZPARAM] = Asolve(n, ionosphereParameters::RESIDUAL, false);
            }

            // See if this solved the potential better than before
            err = sqrt(residualnorm) / sourcenorm;

            if (err < thread_minerr) {
               // If yes, this is our new best solution
               #pragma omp for
               for (uint n = 0; n < nodes.size(); n++) {
                  Node& N = nodes[n];
                  N.parameters[ionosphereParameters::BEST_SOLUTION] = N.parameters[ionosphereParameters::SOLUTION];
               }
               thread_minerr = err;
               failcount = 0;
            } else {
               // If no, keep going with the best one
               #pragma omp for
               for (uint n = 0; n < nodes.size(); n++) {
                  Node& N = nodes[n];
                  N.parameters[ionosphereParameters::SOLUTION] = N.parameters[ionosphereParameters::BEST_SOLUTION];
               }
               failcount++;
            }

            if (thread_minerr < Ionosphere::solverRelativeL2ConvergenceThreshold) {
               break;
            }
            if (failcount > Ionosphere::solverMaxFailureCount || err > Ionosphere::solverMaxErrorGrowthFactor * thread_minerr) {
               thread_nRestarts++;
               break;
            }
         } // while

         int threadID = 0;
#ifdef _OPENMP
         threadID = omp_get_thread_num();
#endif
         if (skipSolve && threadID == 0) {
            // sourcenorm was zero, we return zero; return is not allowed inside threaded region
            minerr = 0;
            minPotentialN = 0;
            maxPotentialN = 0;
            minPotentialS = 0;
            maxPotentialS = 0;
         } else {
            #pragma omp for reduction(max : maxPotentialN, maxPotentialS) reduction(min : minPotentialN, minPotentialS)
            for (uint n = 0; n < nodes.size(); n++) {
               Node& N = nodes.at(n);
               N.parameters.at(ionosphereParameters::SOLUTION) = N.parameters.at(ionosphereParameters::BEST_SOLUTION);
               if (N.x.at(2) > 0) {
                  minPotentialN = min(minPotentialN, N.parameters.at(ionosphereParameters::SOLUTION));
                  maxPotentialN = max(maxPotentialN, N.parameters.at(ionosphereParameters::SOLUTION));
               } else {
                  minPotentialS = min(minPotentialS, N.parameters.at(ionosphereParameters::SOLUTION));
                  maxPotentialS = max(maxPotentialS, N.parameters.at(ionosphereParameters::SOLUTION));
               }
            }
            // Get out the ones we need before exiting the parallel region
            if (threadID == 0) {
               minerr = thread_minerr;
               iteration = thread_iteration;
               nRestarts = thread_nRestarts;
            }
         }

      } // #pragma omp parallel
   }

   // Actual ionosphere object implementation

   Ionosphere::Ionosphere() : SysBoundaryCondition() {}

   Ionosphere::~Ionosphere() {}

   void Ionosphere::addParameters() {

      Readparameters::add<Real>("ionosphere.centerX", "X coordinate of ionosphere center (m)",this->center[0],0.0);
      Readparameters::add<Real>("ionosphere.centerY", "Y coordinate of ionosphere center (m)",this->center[1],0.0);
      Readparameters::add<Real>("ionosphere.centerZ", "Z coordinate of ionosphere center (m)",this->center[2],0.0);
      Readparameters::add<Real>("ionosphere.radius", "Radius of the inner simulation boundary (unit is assumed to be R_E if value < 1000, otherwise m).", Ionosphere::radius,1.0e7);
      Readparameters::add<Real>("ionosphere.innerRadius", "Radius of the ionosphere model (m).", Ionosphere::innerRadius,physicalconstants::R_E+100e3);
      Readparameters::add<uint>("ionosphere.geometry", "Select the geometry of the ionosphere, 0: inf-norm (diamond), 1: 1-norm (square), 2: 2-norm (circle, DEFAULT), 3: 2-norm cylinder aligned with y-axis, use with polar plane/line dipole.", this->geometry,2);
      Readparameters::add<uint>("ionosphere.precedence", "Precedence value of the ionosphere system boundary condition (integer), the higher the stronger.",this->precedence,2);
      Readparameters::add<bool>("ionosphere.reapplyUponRestart", "If 0 (default), keep going with the state existing in the restart file. If 1, calls again applyInitialState. Can be used to change boundary condition behaviour during a run.", this->applyUponRestart,false);
      Readparameters::add<string>("ionosphere.baseShape", "Select the seed mesh geometry for the spherical ionosphere grid. Options are: sphericalFibonacci, tetrahedron, icosahedron.", this->baseShape,std::string("sphericalFibonacci"));
      Readparameters::add<SBC::Ionosphere::IonosphereConductivityModel>("ionosphere.conductivityModel", "Select ionosphere conductivity tensor construction model. Options are: 0=GUMICS style (Vertical B, only SigmaH and SigmaP), 1=Ridley et al 2004 (1000 mho longitudinal conductivity), 2=Koskinen 2011 full conductivity tensor.", Ionosphere::conductivityModel,IonosphereConductivityModel::GUMICS);
      Readparameters::add<Real>("ionosphere.ridleyParallelConductivity", "Constant parallel conductivity value. 1000 mho is given without justification by Ridley et al 2004.", Ionosphere::ridleyParallelConductivity,1000);
      Readparameters::add<int>("ionosphere.fibonacciNodeNum", "Number of nodes in the spherical fibonacci mesh.", this->fibonacciNodeNum,256);
      Readparameters::add<string>("ionosphere.gridFilePath", "Path to the ionosphere grid mesh OBJ or VTK legacy file, if loading grid from file.",this->gridFilePath,std::string(""));
      Readparameters::addComposing("ionosphere.refineMinLatitude", "Refine the grid polewards of the given latitude. Multiple of these lines can be given for successive refinement, paired up with refineMaxLatitude lines.",this->refineMinLatitudes)->expected(0,-1);
      Readparameters::addComposing("ionosphere.refineMaxLatitude", "Refine the grid equatorwards of the given latitude. Multiple of these lines can be given for successive refinement, paired up with refineMinLatitude lines.",this->refineMaxLatitudes)->expected(0,-1);
      Readparameters::add<string>("ionosphere.atmosphericModelFile", "Filename to read the MSIS atmosphere data from (default: NRLMSIS.dat)", this->atmosphericModelFile,std::string("NRLMSIS.dat"));
      Readparameters::add<Real>("ionosphere.recombAlpha", "Ionospheric recombination parameter (m^3/s)", Ionosphere::recombAlpha , 2.4e-13);
      Readparameters::add<string>("ionosphere.ionizationModel", "Ionospheric electron production rate model. Options are: Rees1963, Rees1989, SergienkoIvanov (default), Robinson2020, Juusola2025, FixedSigma, GITMoneWay.", this->ionizationModelString,std::string("SergienkoIvanov"));
      Readparameters::add<string>("ionosphere.externalITFile", "NetCDF file for input coupling of quantities from external thermosphere/ionosphere models.", this->externalITFile,std::string("2DGEL.nc"));
      Readparameters::add<string>("ionosphere.innerBoundaryVDFmode", "Inner boundary VDF construction method. Options ar: FixedMoments, AverageMoments, AverageAllMoments, CopyAndLosscone.", this->VDFmodeString,std::string("FixedMoments"));
      Readparameters::add<Real>("ionosphere.F10_7", "Solar 10.7 cm radio flux (sfu = 10^{-22} W/m^2)", Ionosphere::F10_7,100);
      Readparameters::add<Real>("ionosphere.backgroundIonisation", "Background ionoisation due to cosmic rays (mho)", Ionosphere::backgroundIonisation,0.5);
      Readparameters::add<Real>("ionosphere.fixedSigmaP", "Fixed Pedersen conductivity value for the whole shell, if ionizationModel is 'fixedSigma'",Ionosphere::fixedSigmaP, 10.);
      Readparameters::add<Real>("ionosphere.fixedSigmaH", "Fixed Hall conductivity value for the whole shell, if ionizationModel is 'fixedSigma'",Ionosphere::fixedSigmaH, 0.);
      Readparameters::add<int>("ionosphere.solverMaxIterations", "Maximum number of iterations for the conjugate gradient solver", Ionosphere::solverMaxIterations,2000);
      Readparameters::add<Real>("ionosphere.solverRelativeL2ConvergenceThreshold", "Convergence threshold for the relative L2 metric", Ionosphere::solverRelativeL2ConvergenceThreshold,1e-6);
      Readparameters::add<int>("ionosphere.solverMaxFailureCount", "Maximum number of iterations allowed to diverge before restarting the ionosphere solver", Ionosphere::solverMaxFailureCount,5);
      Readparameters::add<Real>("ionosphere.solverMaxErrorGrowthFactor", "Maximum allowed factor of growth with respect to the minimum error before restarting the ionosphere solver", Ionosphere::solverMaxErrorGrowthFactor,100);
      Readparameters::add<bool>("ionosphere.useEigenSolver","Whether to use Eigen's BiCGSTAB solver over our home-grown BiCG implementation",Ionosphere::useEigenSolver,false);
      Readparameters::add<string>("ionosphere.solverGaugeFixing", "Gauge fixing method of the ionosphere solver. Options are: pole, integral, equator",this->gaugeFixingString,std::string("equator"));
      Readparameters::add<Real>("ionosphere.shieldingLatitude", "Latitude below which the potential is set to zero in the equator gauge fixing scheme (degree)", Ionosphere::shieldingLatitude,70);
      Readparameters::add<bool>("ionosphere.solverPreconditioning", "Use preconditioning for the solver? (0/1)", Ionosphere::solverPreconditioning,true);
      Readparameters::add<bool>("ionosphere.solverUseMinimumResidualVariant", "Use minimum residual variant", Ionosphere::solverUseMinimumResidualVariant,0);
      Readparameters::add<bool>("ionosphere.solverToggleMinimumResidualVariant", "Toggle use of minimum residual variant at every solver restart", Ionosphere::solverToggleMinimumResidualVariant,false);
      Readparameters::add<Real>("ionosphere.earthAngularVelocity", "Angular velocity of inner boundary convection, in rad/s", this->earthAngularVelocity,7.2921159e-5);
      Readparameters::add<Real>("ionosphere.plasmapauseL", "L-shell at which the plasmapause resides (for corotation)", this->plasmapauseL,5.0);
      Readparameters::add<Real>("ionosphere.downmapRadius", "Radius from which FACs are coupled down into the ionosphere. Units are assumed to be RE if value < 1000, otherwise m. If -1: use inner boundary cells.", Ionosphere::downmapRadius,-1.0);
      Readparameters::add<Real>("ionosphere.unmappedNodeRho", "Electron density of ionosphere nodes that do not connect to the magnetosphere domain.", Ionosphere::unmappedNodeRho,1e4);
      Readparameters::add<Real>("ionosphere.unmappedNodeTe", "Electron temperature of ionosphere nodes that do not connect to the magnetosphere domain.", Ionosphere::unmappedNodeTe,1e6);
      Readparameters::add<Real>("ionosphere.couplingTimescale", "Magnetosphere->Ionosphere coupling timescale (seconds, 0=immediate coupling", Ionosphere::couplingTimescale,1.0);
      Readparameters::add<Real>("ionosphere.couplingInterval", "Time interval at which the ionosphere is solved (seconds)", Ionosphere::couplingInterval,0);

      Readparameters::add<string>("ionosphere.downmapSamplingMode", "Method for sampling (smoothing) the downmapped quantities (FACs) to the ionosphere. Options are: Pointwise, Boxcar27.",Ionosphere::downmapSamplingModeStr, std::string("Pointwise"));
      Readparameters::add<Real>("ionosphere.downmapSamplingWidth", "Width for smoothing the Vlasov grid downmapped parameters; see sampling modes for details.",Ionosphere::downmapSamplingWidth, 1.0);

      // Per-population parameters
      for(uint i=0; i< getObjectWrapper().particleSpecies.size(); i++) {

         IonosphereSpeciesParameters *sP=new IonosphereSpeciesParameters();

         speciesParamsRead.push_back(sP);
         const std::string& pop =getObjectWrapper().particleSpecies[i].name;
         Readparameters::add<Real>(pop + "_ionosphere.rho", "Number density of the ionosphere (m^-3)", sP->rho,0.0);
         Readparameters::add<Real>(pop + "_ionosphere.T", "Temperature of the ionosphere (K)", sP->T,0.0);
         Readparameters::add<Real>(pop + "_ionosphere.VX0", "Bulk velocity of ionospheric distribution function in X direction (m/s)",sP->V0[0],0.0);
         Readparameters::add<Real>(pop + "_ionosphere.VY0", "Bulk velocity of ionospheric distribution function in X direction (m/s)", sP->V0[1],0.0);
         Readparameters::add<Real>(pop + "_ionosphere.VZ0", "Bulk velocity of ionospheric distribution function in X direction (m/s)", sP->V0[2],0.0);

    }
   }

   void Ionosphere::getParameters() {


      if(radius < 1000.) {
         // If radii are < 1000, assume they are given in R_E.
         radius *= physicalconstants::R_E;
      }

      if (Ionosphere::downmapSamplingModeStr == "Pointwise") {
          Ionosphere::downmapFACsamplingMode=Pointwise;
      } else if (Ionosphere::downmapSamplingModeStr == "Boxcar27"){
          Ionosphere::downmapFACsamplingMode=Boxcar27;
      } 

      if (VDFmodeString == "FixedMoments") {
         boundaryVDFmode = FixedMoments;
      } else if (VDFmodeString == "AverageMoments") {
         boundaryVDFmode = AverageMoments;
      } else if (VDFmodeString == "AverageAllMoments") {
         boundaryVDFmode = AverageAllMoments;
      } else if (VDFmodeString == "CopyAndLosscone") {
         boundaryVDFmode = CopyAndLosscone;
      } else {
         cerr << "(IONOSPHERE) Unknown inner boundary VDF mode \"" << VDFmodeString << "\". Aborting." << endl;
         abort();
      }


      if (gaugeFixingString == "pole") {
         ionosphereGrid.gaugeFixing = SphericalTriGrid::Pole;
      } else if (gaugeFixingString == "integral") {
         ionosphereGrid.gaugeFixing = SphericalTriGrid::Integral;
      } else if (gaugeFixingString == "equator") {
         ionosphereGrid.gaugeFixing = SphericalTriGrid::Equator;
      } else if (gaugeFixingString == "None") {
         ionosphereGrid.gaugeFixing = SphericalTriGrid::None;
      } else {
         cerr << "(IONOSPHERE) Unknown solver gauge fixing method \"" << gaugeFixingString << "\". Aborting." << endl;
         abort();
      }
 
      if(downmapRadius < 1000.) {
         downmapRadius *= physicalconstants::R_E;
      }
      if (downmapRadius < radius) {
         downmapRadius = radius;
      }

      FieldTracing::fieldTracingParameters.innerBoundaryRadius = this->innerRadius;
 
      if (ionizationModelString == "Rees1963") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::Rees1963;
      } else if (ionizationModelString == "Rees1989") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::Rees1989;
      } else if (ionizationModelString == "SergienkoIvanov") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::SergienkoIvanov;
      } else if (ionizationModelString == "Robinson2020") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::Robinson2020;
      } else if (ionizationModelString == "Juusola2025") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::Juusola2025;
      } else if (ionizationModelString == "FixedSigma") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::FixedSigma;
      } else if (ionizationModelString == "GITMoneWay") {
         ionosphereGrid.ionizationModel = SphericalTriGrid::GITMoneWay;
      } else {
         cerr << "(IONOSPHERE) Unknown ionization production model \"" << ionizationModelString << "\". Aborting." << endl;
         abort();
      }
      //TODO needs to be updated for the new handling?
      this->speciesParams.resize(getObjectWrapper().particleSpecies.size());
      for(uint i=0; i< getObjectWrapper().particleSpecies.size(); i++) {
        IonosphereSpeciesParameters* sP=this->speciesParamsRead.at(i);
        if (Parameters::projectName=="Magnetosphere") {
          projects::Magnetosphere* proj=(projects::Magnetosphere*)getObjectWrapper().project;
          if(sP->T == 0) {
              sP->T=proj->speciesParamsRead.at(i)->T;
          }
          if(sP->rho == 0) {
              sP->rho=proj->speciesParamsRead.at(i)->rho;
          }
        }
        this->speciesParams.at(i)=*sP;
      }
   }

   void Ionosphere::initSysBoundary(
      creal& t,
      Project &project
   ) {
      dynamic = false;

      // Sanity check: the ionosphere only makes sense in 3D simulations
      if (P::xcells_ini == 1 || P::ycells_ini == 1 || P::zcells_ini == 1) {
         cerr << "*************************************************" << endl;
         cerr << "* BIG FAT IONOSPHERE ERROR:                     *" << endl;
         cerr << "*                                               *" << endl;
         cerr << "* You are trying to run a 2D simulation with an *" << endl;
         cerr << "* ionosphere inner boundary. This won't work.   *" << endl;
         cerr << "*                                               *" << endl;
         cerr << "* Most likely, your config file needs to be up- *" << endl;
         cerr << "* dated, changing all mentions of \"ionosphere\"  *" << endl;
         cerr << "* to \"copysphere\".                        *" << endl;
         cerr << "*                                               *" << endl;
         cerr << "* This simulation will now crash in the friend- *" << endl;
         cerr << "* liest way possible.                           *" << endl;
         cerr << "*************************************************" << endl;
         abort();
      }

      // Initialize ionosphere mesh base shape
      if (baseShape == "icosahedron") {
         ionosphereGrid.initializeIcosahedron();
      } else if (baseShape == "octahedron") {
         ionosphereGrid.initializeOctahedron();
      } else if (baseShape == "tetrahedron") {
         ionosphereGrid.initializeTetrahedron();
      } else if (baseShape == "sphericalFibonacci") {
         ionosphereGrid.initializeSphericalFibonacci(fibonacciNodeNum);
      } else if(baseShape == "fromFile") {
         ionosphereGrid.initializeGridFromFile(gridFilePath);
      } else {
         cerr << "(IONOSPHERE) Unknown mesh base shape \"" << baseShape << "\". Aborting." << endl;
         abort();
      }

      // Refine the base shape to acheive desired resolution
      auto refineBetweenLatitudes = [](Real phi1, Real phi2) -> void {
         uint numElems = ionosphereGrid.elements.size();

         for (uint i = 0; i < numElems; i++) {
            Real mean_z = 0;
            mean_z = ionosphereGrid.nodes[ionosphereGrid.elements[i].corners[0]].x[2];
            mean_z += ionosphereGrid.nodes[ionosphereGrid.elements[i].corners[1]].x[2];
            mean_z += ionosphereGrid.nodes[ionosphereGrid.elements[i].corners[2]].x[2];
            mean_z /= 3.;

            if (fabs(mean_z) >= sin(phi1 * M_PI / 180.) * Ionosphere::innerRadius && fabs(mean_z) <= sin(phi2 * M_PI / 180.) * Ionosphere::innerRadius) {
               ionosphereGrid.subdivideElement(i);
            }
         }
      };

      // Refine the mesh between the given latitudes
      for (uint i = 0; i < max(refineMinLatitudes.size(), refineMaxLatitudes.size()); i++) {
         Real lmin;
         if (i < refineMinLatitudes.size()) {
            lmin = refineMinLatitudes[i];
         } else {
            lmin = 0.;
         }
         Real lmax;
         if (i < refineMaxLatitudes.size()) {
            lmax = refineMaxLatitudes[i];
         } else {
            lmax = 90.;
         }
         refineBetweenLatitudes(lmin, lmax);
      }
      ionosphereGrid.stitchRefinementInterfaces();

      // Set up ionospheric atmosphere model
      ionosphereGrid.readAtmosphericModelFile(atmosphericModelFile.c_str());

      // iniSysBoundary is only called once, generateTemplateCell must
      // init all particle species
      generateTemplateCell();
   }

   static Real getR(creal x, creal y, creal z, uint geometry, Real center[3]) {

      Real r;

      switch (geometry) {
      case 0:
         // infinity-norm, result is a diamond/square with diagonals aligned on the axes in 2D
         r = fabs(x - center[0]) + fabs(y - center[1]) + fabs(z - center[2]);
         break;
      case 1:
         // 1-norm, result is is a grid-aligned square in 2D
         r = max(max(fabs(x - center[0]), fabs(y - center[1])), fabs(z - center[2]));
         break;
      case 2:
         // 2-norm (Cartesian), result is a circle in 2D
         r = sqrt((x - center[0]) * (x - center[0]) + (y - center[1]) * (y - center[1]) + (z - center[2]) * (z - center[2]));
         break;
      case 3:
         // 2-norm (Cartesian) cylinder aligned on y-axis
         r = sqrt((x - center[0]) * (x - center[0]) + (z - center[2]) * (z - center[2]));
         break;
      default:
         std::cerr << __FILE__ << ":" << __LINE__ << ":" << "ionosphere.geometry has to be 0, 1 or 2." << std::endl;
         abort();
      }

      return r;
   }

   void Ionosphere::assignSysBoundary(dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid, fsgrids::technicalspan technical, FieldSolverGrid& fsgrid) {
      const vector<CellID>& cells = getLocalCells();
      for (uint i = 0; i < cells.size(); i++) {
         if (mpiGrid[cells[i]]->sysBoundaryFlag == sysboundarytype::DO_NOT_COMPUTE) {
            continue;
         }

         creal* const cellParams = &(mpiGrid[cells[i]]->parameters[0]);
         creal dx = cellParams[CellParams::DX];
         creal dy = cellParams[CellParams::DY];
         creal dz = cellParams[CellParams::DZ];
         creal x = cellParams[CellParams::XCRD] + 0.5 * dx;
         creal y = cellParams[CellParams::YCRD] + 0.5 * dy;
         creal z = cellParams[CellParams::ZCRD] + 0.5 * dz;

         if (getR(x, y, z, this->geometry, this->center) < this->radius) {
            mpiGrid[cells[i]]->sysBoundaryFlag = this->getIndex();
         }
      }
   }

   void Ionosphere::applyInitialState(dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid, fsgrids::technicalspan technical, FieldSolverGrid& fsgrid, fsgrids::perbspan perb, fsgrids::bgbspan bgb, Project& project) {
      const vector<CellID>& cells = getLocalCells();
      // #pragma omp parallel for
      for (uint i = 0; i < cells.size(); ++i) {
         SpatialCell* cell = mpiGrid[cells[i]];
         if (cell->sysBoundaryFlag != this->getIndex())
            continue;

         for (uint popID = 0; popID < getObjectWrapper().particleSpecies.size(); ++popID) {
            setCellFromTemplate(cell, popID);
#ifdef DEBUG_VLASIATOR
            // Verify current mesh and blocks
            if (!cell->checkMesh(popID)) {
               printf("ERROR in vmesh check: %s at %d\n", __FILE__, __LINE__);
            }
#endif
         }
      }
   }

   std::array<Real, 3> Ionosphere::fieldSolverGetNormalDirection(fsgrids::technicalspan technical, FieldSolverGrid& fsgrid, cint i, cint j, cint k) {
      phiprof::Timer timer{"Ionosphere::fieldSolverGetNormalDirection"};
      std::array<Real, 3> normalDirection{{0.0, 0.0, 0.0}};

      static creal DIAG2 = 1.0 / sqrt(2.0);
      static creal DIAG3 = 1.0 / sqrt(3.0);
      const auto& gridSpacing = fsgrid.getGridSpacing();

      creal dx = gridSpacing[0];
      creal dy = gridSpacing[1];
      creal dz = gridSpacing[2];
      const std::array<fsgrid::FsSize_t, 3> globalIndices = fsgrid.localToGlobal(i, j, k);
      creal x = P::xmin + (convert<Real>(globalIndices[0]) + 0.5) * dx;
      creal y = P::ymin + (convert<Real>(globalIndices[1]) + 0.5) * dy;
      creal z = P::zmin + (convert<Real>(globalIndices[2]) + 0.5) * dz;
      creal xsign = divideIfNonZero(x, fabs(x));
      creal ysign = divideIfNonZero(y, fabs(y));
      creal zsign = divideIfNonZero(z, fabs(z));

      Real length = 0.0;

      if (Parameters::xcells_ini == 1) {
         if (Parameters::ycells_ini == 1) {
            if (Parameters::zcells_ini == 1) {
               // X,Y,Z
               std::cerr << __FILE__ << ":" << __LINE__ << ":" << "What do you expect to do with a single-cell simulation of ionosphere boundary type? Stop kidding." << std::endl;
               abort();
               // end of X,Y,Z
            } else {
               // X,Y
               normalDirection[2] = zsign;
               // end of X,Y
            }
         } else if (Parameters::zcells_ini == 1) {
            // X,Z
            normalDirection[1] = ysign;
            // end of X,Z
         } else {
            // X
            switch (this->geometry) {
            case 0:
               normalDirection[1] = DIAG2 * ysign;
               normalDirection[2] = DIAG2 * zsign;
               break;
            case 1:
               if (fabs(y) == fabs(z)) {
                  normalDirection[1] = ysign * DIAG2;
                  normalDirection[2] = zsign * DIAG2;
                  break;
               }
               if (fabs(y) > (this->radius - dy)) {
                  normalDirection[1] = ysign;
                  break;
               }
               if (fabs(z) > (this->radius - dz)) {
                  normalDirection[2] = zsign;
                  break;
               }
               if (fabs(y) > (this->radius - 2.0 * dy)) {
                  normalDirection[1] = ysign;
                  break;
               }
               if (fabs(z) > (this->radius - 2.0 * dz)) {
                  normalDirection[2] = zsign;
                  break;
               }
               break;
            case 2:
               length = sqrt(y * y + z * z);
               normalDirection[1] = y / length;
               normalDirection[2] = z / length;
               break;
            default:
               std::cerr << __FILE__ << ":" << __LINE__ << ":" << "ionosphere.geometry has to be 0, 1 or 2 with this grid shape." << std::endl;
               abort();
            }
            // end of X
         }
      } else if (Parameters::ycells_ini == 1) {
         if (Parameters::zcells_ini == 1) {
            // Y,Z
            normalDirection[0] = xsign;
            // end of Y,Z
         } else {
            // Y
            switch (this->geometry) {
            case 0:
               normalDirection[0] = DIAG2 * xsign;
               normalDirection[2] = DIAG2 * zsign;
               break;
            case 1:
               if (fabs(x) == fabs(z)) {
                  normalDirection[0] = xsign * DIAG2;
                  normalDirection[2] = zsign * DIAG2;
                  break;
               }
               if (fabs(x) > (this->radius - dx)) {
                  normalDirection[0] = xsign;
                  break;
               }
               if (fabs(z) > (this->radius - dz)) {
                  normalDirection[2] = zsign;
                  break;
               }
               if (fabs(x) > (this->radius - 2.0 * dx)) {
                  normalDirection[0] = xsign;
                  break;
               }
               if (fabs(z) > (this->radius - 2.0 * dz)) {
                  normalDirection[2] = zsign;
                  break;
               }
               break;
            case 2:
            case 3:
               length = sqrt(x * x + z * z);
               normalDirection[0] = x / length;
               normalDirection[2] = z / length;
               break;
            default:
               std::cerr << __FILE__ << ":" << __LINE__ << ":" << "ionosphere.geometry has to be 0, 1, 2 or 3 with this grid shape." << std::endl;
               abort();
            }
            // end of Y
         }
      } else if (Parameters::zcells_ini == 1) {
         // Z
         switch (this->geometry) {
         case 0:
            normalDirection[0] = DIAG2 * xsign;
            normalDirection[1] = DIAG2 * ysign;
            break;
         case 1:
            if (fabs(x) == fabs(y)) {
               normalDirection[0] = xsign * DIAG2;
               normalDirection[1] = ysign * DIAG2;
               break;
            }
            if (fabs(x) > (this->radius - dx)) {
               normalDirection[0] = xsign;
               break;
            }
            if (fabs(y) > (this->radius - dy)) {
               normalDirection[1] = ysign;
               break;
            }
            if (fabs(x) > (this->radius - 2.0 * dx)) {
               normalDirection[0] = xsign;
               break;
            }
            if (fabs(y) > (this->radius - 2.0 * dy)) {
               normalDirection[1] = ysign;
               break;
            }
            break;
         case 2:
            length = sqrt(x * x + y * y);
            normalDirection[0] = x / length;
            normalDirection[1] = y / length;
            break;
         default:
            std::cerr << __FILE__ << ":" << __LINE__ << ":" << "ionosphere.geometry has to be 0, 1 or 2 with this grid shape." << std::endl;
            abort();
         }
         // end of Z
      } else {
         // 3D
         switch (this->geometry) {
         case 0:
            normalDirection[0] = DIAG3 * xsign;
            normalDirection[1] = DIAG3 * ysign;
            normalDirection[2] = DIAG3 * zsign;
            break;
         case 1:
            if (fabs(x) == fabs(y) && fabs(x) == fabs(z) && fabs(x) > this->radius - dx) {
               normalDirection[0] = xsign * DIAG3;
               normalDirection[1] = ysign * DIAG3;
               normalDirection[2] = zsign * DIAG3;
               break;
            }
            if (fabs(x) == fabs(y) && fabs(x) == fabs(z) && fabs(x) > this->radius - 2.0 * dx) {
               normalDirection[0] = xsign * DIAG3;
               normalDirection[1] = ysign * DIAG3;
               normalDirection[2] = zsign * DIAG3;
               break;
            }
            if (fabs(x) == fabs(y) && fabs(x) > this->radius - dx && fabs(z) < this->radius - dz) {
               normalDirection[0] = xsign * DIAG2;
               normalDirection[1] = ysign * DIAG2;
               normalDirection[2] = 0.0;
               break;
            }
            if (fabs(y) == fabs(z) && fabs(y) > this->radius - dy && fabs(x) < this->radius - dx) {
               normalDirection[0] = 0.0;
               normalDirection[1] = ysign * DIAG2;
               normalDirection[2] = zsign * DIAG2;
               break;
            }
            if (fabs(x) == fabs(z) && fabs(x) > this->radius - dx && fabs(y) < this->radius - dy) {
               normalDirection[0] = xsign * DIAG2;
               normalDirection[1] = 0.0;
               normalDirection[2] = zsign * DIAG2;
               break;
            }
            if (fabs(x) == fabs(y) && fabs(x) > this->radius - 2.0 * dx && fabs(z) < this->radius - 2.0 * dz) {
               normalDirection[0] = xsign * DIAG2;
               normalDirection[1] = ysign * DIAG2;
               normalDirection[2] = 0.0;
               break;
            }
            if (fabs(y) == fabs(z) && fabs(y) > this->radius - 2.0 * dy && fabs(x) < this->radius - 2.0 * dx) {
               normalDirection[0] = 0.0;
               normalDirection[1] = ysign * DIAG2;
               normalDirection[2] = zsign * DIAG2;
               break;
            }
            if (fabs(x) == fabs(z) && fabs(x) > this->radius - 2.0 * dx && fabs(y) < this->radius - 2.0 * dy) {
               normalDirection[0] = xsign * DIAG2;
               normalDirection[1] = 0.0;
               normalDirection[2] = zsign * DIAG2;
               break;
            }
            if (fabs(x) > (this->radius - dx)) {
               normalDirection[0] = xsign;
               break;
            }
            if (fabs(y) > (this->radius - dy)) {
               normalDirection[1] = ysign;
               break;
            }
            if (fabs(z) > (this->radius - dz)) {
               normalDirection[2] = zsign;
               break;
            }
            if (fabs(x) > (this->radius - 2.0 * dx)) {
               normalDirection[0] = xsign;
               break;
            }
            if (fabs(y) > (this->radius - 2.0 * dy)) {
               normalDirection[1] = ysign;
               break;
            }
            if (fabs(z) > (this->radius - 2.0 * dz)) {
               normalDirection[2] = zsign;
               break;
            }
            break;
         case 2:
            length = sqrt(x * x + y * y + z * z);
            normalDirection[0] = x / length;
            normalDirection[1] = y / length;
            normalDirection[2] = z / length;
            break;
         case 3:
            length = sqrt(x * x + z * z);
            normalDirection[0] = x / length;
            normalDirection[2] = z / length;
            break;
         default:
            std::cerr << __FILE__ << ":" << __LINE__ << ":" << "ionosphere.geometry has to be 0, 1, 2 or 3 with this grid shape." << std::endl;
            abort();
         }
         // end of 3D
      }

      return normalDirection;
   }

   /*! We want here to
    *
    * -- Average perturbed face B from the nearest neighbours
    *
    * -- Retain only the normal components of perturbed face B
    *
    *  This advanced magic lead to trouble when merging, so check it still works correctly
    */
   Real Ionosphere::fieldSolverBoundaryCondMagneticField(
      fsgrids::perbspan b,
      fsgrids::constbgbspan bgb,
      fsgrids::consttechnicalspan technical,
      const std::array<Real, 3>& gridSpacing,
      const std::array<fsgrid::FsSize_t, 3>& globalCoordinates,
      const fsgrid::FsStencil& stencil,
      cuint component
   ) {
      const uint32_t perbComponent = fsgrids::bfield::PERBX + component;
      const uint32_t bitfield = 1 << component;

      // clang-format off
      static constexpr std::array permutations = {
          std::array {
              0, 1, 2, 3, 4, 5,
          },
          std::array {
              2, 3, 0, 1, 4, 5,
          },
          std::array {
              4, 5, 0, 1, 2, 3,
          },
      };

      const std::array permutation = permutations[component];

     const std::array<size_t, 6> inds = {
         stencil.moo(),
         stencil.poo(),
         stencil.omo(),
         stencil.opo(),
         stencil.oom(),
         stencil.oop(),
     };
      // clang-format on

      auto bitFieldSet = [&bitfield](auto& tech) { return (tech.SOLVE & bitfield) == bitfield; };
      auto sbLayerIsOne = [](auto& tech) { return tech.sysBoundaryLayer == 1; };
      auto averageNeigbours = [&technical, &b, &inds, &permutation, &perbComponent, &bitFieldSet](auto begin, auto end, auto& sum, auto& nCells) {
         for (size_t i = begin; i < end; i++) {
            const auto j = inds[permutation[i]];
            if (bitFieldSet(technical[j])) {
               sum += b[j][perbComponent];
               nCells++;
            }
         }
      };

      auto averageAllNeighbours = [&stencil, &technical, &b, &perbComponent](auto predicateLambda, auto& sum, auto& nCells) {
         for (const auto& i : stencil.indices()) {
            if (predicateLambda(technical[i])) {
               sum += b[i][perbComponent];
               nCells++;
            }
         }
      };

      Real sum = 0.0;
      uint nCells = 0;
      if (sbLayerIsOne(technical[stencil.ooo()])) {
         averageNeigbours(0ul, 2ul, sum, nCells);

         if (nCells == 0) {
            averageNeigbours(2ul, 6ul, sum, nCells);
         }

         if (nCells == 0) {
            averageAllNeighbours(bitFieldSet, sum, nCells);
         }
      } else {
         // L2 cells
         averageAllNeighbours(sbLayerIsOne, sum, nCells);
      }

      if (nCells == 0) {
         cerr << __FILE__ << ":" << __LINE__ << ": ERROR: this should not have fallen through." << endl;
         sum = 0.0;
         nCells = 1;
      }

      return sum / nCells;
   }

   void Ionosphere::fieldSolverBoundaryCondElectricField(fsgrids::efieldspan e, const fsgrid::FsStencil& stencil, cuint component) {
      e[stencil.ooo()][fsgrids::efield::EX + component] = 0.0;
   }

   void Ionosphere::fieldSolverBoundaryCondHallElectricField(fsgrids::ehallspan ehall, const fsgrid::FsStencil& stencil, cuint component) {
      std::array<Real, fsgrids::ehall::N_EHALL>& cp = ehall[stencil.ooo()];
      switch (component) {
      case 0:
         cp[fsgrids::ehall::EXHALL_000_100] = 0.0;
         cp[fsgrids::ehall::EXHALL_010_110] = 0.0;
         cp[fsgrids::ehall::EXHALL_001_101] = 0.0;
         cp[fsgrids::ehall::EXHALL_011_111] = 0.0;
         break;
      case 1:
         cp[fsgrids::ehall::EYHALL_000_010] = 0.0;
         cp[fsgrids::ehall::EYHALL_100_110] = 0.0;
         cp[fsgrids::ehall::EYHALL_001_011] = 0.0;
         cp[fsgrids::ehall::EYHALL_101_111] = 0.0;
         break;
      case 2:
         cp[fsgrids::ehall::EZHALL_000_001] = 0.0;
         cp[fsgrids::ehall::EZHALL_100_101] = 0.0;
         cp[fsgrids::ehall::EZHALL_010_011] = 0.0;
         cp[fsgrids::ehall::EZHALL_110_111] = 0.0;
         break;
      default:
         cerr << __FILE__ << ":" << __LINE__ << ":" << " Invalid component" << endl;
      }
   }

   void Ionosphere::fieldSolverBoundaryCondGradPeElectricField(fsgrids::egradpespan EGradPe, const fsgrid::FsStencil& stencil, cuint component) {
      EGradPe[stencil.ooo()][fsgrids::egradpe::EXGRADPE + component] = 0.0;
   }

   void Ionosphere::fieldSolverBoundaryCondDerivatives(fsgrids::dperbspan dperb, fsgrids::dmomentsspan dmoments, const fsgrid::FsStencil& stencil, cuint RKCase, cuint component) {
      this->setCellDerivativesToZero(dperb, dmoments, stencil, component);
   }

   void Ionosphere::fieldSolverBoundaryCondBVOLDerivatives(fsgrids::volspan vols, const fsgrid::FsStencil& stencil, cuint component) {
      // FIXME This should be OK as the BVOL derivatives are only used for Lorentz force JXB, which is not applied on the ionosphere cells.
      this->setCellBVOLDerivativesToZero(vols, stencil, component);
   }

   void Ionosphere::mapCellPotentialAndGetEXBDrift(std::array<Real, CellParams::N_SPATIAL_CELL_PARAMS>& cellParams) {
      // Get potential upmapped from six points
      // (Cell's face centres)
      // inside the cell to calculate E
      const Real xmin = cellParams[CellParams::XCRD];
      const Real ymin = cellParams[CellParams::YCRD];
      const Real zmin = cellParams[CellParams::ZCRD];
      const Real xmax = xmin + cellParams[CellParams::DX];
      const Real ymax = ymin + cellParams[CellParams::DY];
      const Real zmax = zmin + cellParams[CellParams::DZ];
      const Real xcen = 0.5 * (xmin + xmax);
      const Real ycen = 0.5 * (ymin + ymax);
      const Real zcen = 0.5 * (zmin + zmax);
      std::array<std::array<Real, 3>, 6> tracepoints;
      tracepoints[0] = {xmin, ycen, zcen};
      tracepoints[1] = {xmax, ycen, zcen};
      tracepoints[2] = {xcen, ymin, zcen};
      tracepoints[3] = {xcen, ymax, zcen};
      tracepoints[4] = {xcen, ycen, zmin};
      tracepoints[5] = {xcen, ycen, zmax};
      std::array<Real, 6> potentials;
      for (int i = 0; i < 6; i++) {
         // Get potential at each of these 6 points
         potentials[i] = ionosphereGrid.interpolateUpmappedPotential(tracepoints[i]);
      }

      // Calculate E from potential differences as E = -grad(phi)
      Vec3d E({
         (potentials[0] - potentials[1]) / cellParams[CellParams::DX],
         (potentials[2] - potentials[3]) / cellParams[CellParams::DY],
         (potentials[4] - potentials[5]) / cellParams[CellParams::DZ]});
      Vec3d B({
         cellParams[CellParams::BGBXVOL] + cellParams[CellParams::PERBXVOL],
         cellParams[CellParams::BGBYVOL] + cellParams[CellParams::PERBYVOL],
         cellParams[CellParams::BGBZVOL] + cellParams[CellParams::PERBZVOL]});

      // Add E from neutral wind convection for all cells with L <= 5
      Vec3d Omega(0, 0, Ionosphere::earthAngularVelocity); // Earth rotation vector
      Vec3d r(xcen, ycen, zcen);
      Vec3d vn = cross_product(Omega, r);

      Real radius = vector_length(r);
      if (radius / physicalconstants::R_E <= Ionosphere::plasmapauseL * (r[0] * r[0] + r[1] * r[1]) / (radius * radius)) {
         E -= cross_product(vn, B);
      }

      const Real Bsqr = B[0] * B[0] + B[1] * B[1] + B[2] * B[2];

      // Calculate cell bulk velocity as E x B / B^2
      cellParams[CellParams::BULKV_FORCING_X] = (E[1] * B[2] - E[2] * B[1]) / Bsqr;
      cellParams[CellParams::BULKV_FORCING_Y] = (E[2] * B[0] - E[0] * B[2]) / Bsqr;
      cellParams[CellParams::BULKV_FORCING_Z] = (E[0] * B[1] - E[1] * B[0]) / Bsqr;
   }

   void Ionosphere::vlasovBoundaryCondition(dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid, const CellID& cellID, const uint popID, const bool calculate_V_moments) {
      // TODO Make this a more elegant solution
      // Now it's hacky as the counter is incremented in vlasiator.cpp
      if (globalflags::ionosphereJustSolved) { // else we don't update this boundary

         // If we are to couple to the ionosphere grid, we better be part of its communicator.
         assert(ionosphereGrid.communicator != MPI_COMM_NULL);

         mapCellPotentialAndGetEXBDrift(mpiGrid[cellID]->parameters);
         std::array<Real, 3> vDrift = {mpiGrid[cellID]->parameters[CellParams::BULKV_FORCING_X], mpiGrid[cellID]->parameters[CellParams::BULKV_FORCING_Y], mpiGrid[cellID]->parameters[CellParams::BULKV_FORCING_Z]};

         // Select representative moments for the VDFs
         Real temperature = 0;
         Real density = 0;
         switch (boundaryVDFmode) {
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wimplicit-fallthrough"
         case FixedMoments:
            density = speciesParams[popID].rho;
            temperature = speciesParams[popID].T;
            break;
         case AverageAllMoments: // Fall through (handled by if further down)
         case AverageMoments:
            // Maxwellian VDF boundary modes
            {
               Real pressure = 0, vx = 0, vy = 0, vz = 0;
               // Average density and temperature from the nearest cells
               const vector<CellID>& closestCells = getAllClosestNonsysboundaryCells(cellID);
               for (CellID celli : closestCells) {
                  density += mpiGrid[celli]->parameters[CellParams::RHOM];
                  pressure += mpiGrid[celli]->parameters[CellParams::P_11] + mpiGrid[celli]->parameters[CellParams::P_22] + mpiGrid[celli]->parameters[CellParams::P_33];
                  vx += mpiGrid[celli]->parameters[CellParams::VX];
                  vy += mpiGrid[celli]->parameters[CellParams::VY];
                  vz += mpiGrid[celli]->parameters[CellParams::VZ];
               }
               density /= closestCells.size() * physicalconstants::MASS_PROTON;
               vx /= closestCells.size();
               vy /= closestCells.size();
               vz /= closestCells.size();
               pressure /= 3.0 * closestCells.size();
               // TODO make this multipop
               temperature = pressure / (density * physicalconstants::K_B);

               if (boundaryVDFmode == AverageAllMoments) {
                  vDrift[0] += vx;
                  vDrift[1] += vy;
                  vDrift[2] += vz;
               }
            }
            break;
         case CopyAndLosscone:
            // This is handled below
            break;
         }
#pragma GCC diagnostic pop

         // Fill velocity space
         switch (boundaryVDFmode) {
         case FixedMoments:
         case AverageAllMoments:
         case AverageMoments: {
            // Fill velocity space with new maxwellian data
            SpatialCell& cell = *mpiGrid[cellID];
            cell.clear(popID, false); // Clear previous velocity space completely, do not de-allocate memory
            creal initRho = density;
            creal initT = temperature;
            creal initV0X = vDrift[0];
            creal initV0Y = vDrift[1];
            creal initV0Z = vDrift[2];
            creal mass = getObjectWrapper().particleSpecies[popID].mass;

            // Find list of blocks to initialize.
            const uint nRequested = SBC::findMaxwellianBlocksToInitialize(popID, cell, initRho, initT, initV0X, initV0Y, initV0Z);
            // stores in vmesh->getGrid() (localToGlobalMap)
            // with count in cell.get_population(popID).N_blocks

            // Resize and populate mesh
            cell.prepare_to_receive_blocks(popID);

            // Set the reservation value (capacity is increased in add_velocity_blocks

            // const Realf minValue = cell.getVelocityBlockMinValue(popID);

            // fills v-space into target

#ifdef USE_GPU
            vmesh::VelocityMesh* vmesh = cell.dev_get_velocity_mesh(popID);
            vmesh::VelocityBlockContainer* VBC = cell.dev_get_velocity_blocks(popID);
#else
            vmesh::VelocityMesh* vmesh = cell.get_velocity_mesh(popID);
            vmesh::VelocityBlockContainer* VBC = cell.get_velocity_blocks(popID);
#endif
            // Loop over blocks
            Realf rhosum = 0;
            arch::parallel_reduce<arch::null>(
                {WID, WID, WID, nRequested},
                ARCH_LOOP_LAMBDA(const uint i, const uint j, const uint k, const uint initIndex, Realf* lsum) {
                   vmesh::GlobalID* GIDlist = vmesh->getGrid()->data();
                   Realf* bufferData = VBC->getData();
                   const vmesh::GlobalID blockGID = GIDlist[initIndex];
                   // Calculate parameters for new block
                   Real blockCoords[6];
                   vmesh->getBlockInfo(blockGID, &blockCoords[0]);
                   creal vxBlock = blockCoords[0];
                   creal vyBlock = blockCoords[1];
                   creal vzBlock = blockCoords[2];
                   creal dvxCell = blockCoords[3];
                   creal dvyCell = blockCoords[4];
                   creal dvzCell = blockCoords[5];
                   ARCH_INNER_BODY(i, j, k, initIndex, lsum) {
                      creal vx = vxBlock + (i + 0.5) * dvxCell - initV0X;
                      creal vy = vyBlock + (j + 0.5) * dvyCell - initV0Y;
                      creal vz = vzBlock + (k + 0.5) * dvzCell - initV0Z;
                      const Realf value = projects::MaxwellianPhaseSpaceDensity(vx, vy, vz, initT, initRho, mass);
                      bufferData[initIndex * WID3 + k * WID2 + j * WID + i] = value;
                      // lsum[0] += value;
                   };
                },
                rhosum);

#ifdef USE_GPU
            // Set and apply the reservation value
            cell.setReservation(popID, nRequested, true); // Force to this value
            cell.applyReservation(popID);
#endif
         } // end case several
         break;
         case CopyAndLosscone: {
            // GPUTODO: Untested after porting to new initialization
            Real vNeighboursX = 0;
            Real vNeighboursY = 0;
            Real vNeighboursZ = 0;
            Real pressure = 0;
            // Get moments from the nearest cells
            const vector<CellID>& closestCells = getAllClosestNonsysboundaryCells(cellID);
            for (CellID celli : closestCells) {
               density += mpiGrid[celli]->parameters[CellParams::RHOM];
               pressure += mpiGrid[celli]->parameters[CellParams::P_11] + mpiGrid[celli]->parameters[CellParams::P_22] + mpiGrid[celli]->parameters[CellParams::P_33];
               vNeighboursX += mpiGrid[celli]->parameters[CellParams::VX];
               vNeighboursY += mpiGrid[celli]->parameters[CellParams::VY];
               vNeighboursZ += mpiGrid[celli]->parameters[CellParams::VZ];
            }
            density /= closestCells.size() * physicalconstants::MASS_PROTON;
            pressure /= 3.0 * closestCells.size();
            vNeighboursX /= closestCells.size();
            vNeighboursY /= closestCells.size();
            vNeighboursZ /= closestCells.size();
            creal temperature = pressure / (density * physicalconstants::K_B);
            // Fill velocity space with new VDF data. This consists of three parts:
            // 1. For the downwards-moving part of the VDF (dot(v,r) < 0), simply fill a maxwellian with the averaged density and pressure.
            // 2. For upwards-moving velocity cells outside the loss cone, take the reflected value from point 1.
            // 3. Add an ionospheric outflow maxwellian.
            SpatialCell& cell = *mpiGrid[cellID];
            creal BX = cell.parameters[CellParams::BGBXVOL] + cell.parameters[CellParams::PERBXVOL];
            creal BY = cell.parameters[CellParams::BGBYVOL] + cell.parameters[CellParams::PERBYVOL];
            creal BZ = cell.parameters[CellParams::BGBZVOL] + cell.parameters[CellParams::PERBZVOL];
            const Real Bsqr = BX * BX + BY * BY + BZ * BZ;
            creal RX = cell.parameters[CellParams::XCRD] + 0.5 * cell.parameters[CellParams::DX];
            creal RY = cell.parameters[CellParams::YCRD] + 0.5 * cell.parameters[CellParams::DY];
            creal RZ = cell.parameters[CellParams::ZCRD] + 0.5 * cell.parameters[CellParams::DZ];

            cell.clear(popID, false); // Clear previous velocity space completely, do not de-allocate memory
            creal initRho = speciesParams[popID].rho;
            creal initT = speciesParams[popID].T;
            creal initV0X = vDrift[0];
            creal initV0Y = vDrift[1];
            creal initV0Z = vDrift[2];
            creal mass = getObjectWrapper().particleSpecies[popID].mass;

            // Find list of blocks to initialize.
            // WARNING: This now only finds blocks based on the outflow population, not including the copied losscone.
            const uint nRequested = SBC::findMaxwellianBlocksToInitialize(popID, cell, initRho, initT, initV0X, initV0Y, initV0Z);
            // stores in vmesh->getGrid() (localToGlobalMap)
            // with count in cell.get_population(popID).N_blocks

            // Resize and populate mesh
            cell.prepare_to_receive_blocks(popID);

            // Set the reservation value (capacity is increased in add_velocity_blocks
            // const Realf minValue = cell.getVelocityBlockMinValue(popID);

            // fills v-space into target

#ifdef USE_GPU
            vmesh::VelocityMesh* vmesh = cell.dev_get_velocity_mesh(popID);
            vmesh::VelocityBlockContainer* VBC = cell.dev_get_velocity_blocks(popID);
#else
            vmesh::VelocityMesh* vmesh = cell.get_velocity_mesh(popID);
            vmesh::VelocityBlockContainer* VBC = cell.get_velocity_blocks(popID);
#endif
            // Loop over blocks
            Realf rhosum = 0;
            arch::parallel_reduce<arch::null>(
                {WID, WID, WID, nRequested},
                ARCH_LOOP_LAMBDA(const uint i, const uint j, const uint k, const uint initIndex, Realf* lsum) {
                   vmesh::GlobalID* GIDlist = vmesh->getGrid()->data();
                   Realf* bufferData = VBC->getData();
                   const vmesh::GlobalID blockGID = GIDlist[initIndex];
                   // Calculate parameters for new block
                   Real blockCoords[6];
                   vmesh->getBlockInfo(blockGID, &blockCoords[0]);
                   creal vxBlock = blockCoords[0];
                   creal vyBlock = blockCoords[1];
                   creal vzBlock = blockCoords[2];
                   creal dvxCell = blockCoords[3];
                   creal dvyCell = blockCoords[4];
                   creal dvzCell = blockCoords[5];
                   ARCH_INNER_BODY(i, j, k, initIndex, lsum) {
                      creal vx = vxBlock + (i + 0.5) * dvxCell;
                      creal vy = vyBlock + (j + 0.5) * dvyCell;
                      creal vz = vzBlock + (k + 0.5) * dvzCell;

                      // Calculate pitchangle cosine
                      creal mu = (vx * BX + vy * BY + vz * BZ) / sqrt(Bsqr) / sqrt(vx * vx + vy * vy + vz * vz);
                      // Radial velocity component
                      creal rlength = sqrt(RX * RX + RY * RY + RZ * RZ);
                      creal RnormX = RX / rlength;
                      creal RnormY = RY / rlength;
                      creal RnormZ = RZ / rlength;
                      creal vdotr = (vx * RnormX + vy * RnormY * vz * RnormZ);

                      // v_r = -v_r = -r <v, r> (where r is normalized)
                      // => v = v - 2*r <r,v>
                      creal vNeighboursdotr = (vNeighboursX * RnormX + vNeighboursY * RnormY + vNeighboursZ * RnormZ);
                      creal vNeighboursMirroredX = vNeighboursX - 2 * RnormX * vNeighboursdotr;
                      creal vNeighboursMirroredY = vNeighboursY - 2 * RnormY * vNeighboursdotr;
                      creal vNeighboursMirroredZ = vNeighboursZ - 2 * RnormZ * vNeighboursdotr;
                      Realf value = 0;
                      if (vdotr < 0) {
                         value = projects::MaxwellianPhaseSpaceDensity(vx - vNeighboursX, vy - vNeighboursY, vz - vNeighboursZ, temperature, density, mass);
                      } else {
                         if (1 - mu * mu < sqrt(Bsqr) / 5e-5) {
                            // outside the loss cone
                            value = projects::MaxwellianPhaseSpaceDensity(vx - 2 * RnormX * vdotr - vNeighboursMirroredX, vy - 2 * RnormY * vdotr - vNeighboursMirroredY, vz - 2 * RnormZ * vdotr - vNeighboursMirroredZ, temperature, density, mass);
                         } else {
                            // Inside the loss cone
                            value = 0;
                         }
                      }
                      // Add ionospheric outflow maxwellian on top.
                      value += projects::MaxwellianPhaseSpaceDensity(vx - initV0X, vy - initV0Y, vz - initV0Z, initT, initRho, mass);
                      bufferData[initIndex * WID3 + k * WID2 + j * WID + i] = value;
                      // lsum[0] += value;
                   };
                },
                rhosum);

#ifdef USE_GPU
            // Set and apply the reservation value
            cell.setReservation(popID, nRequested, true); // Force to this value
            cell.applyReservation(popID);
#endif
         } // end case CopyAndLosscone
         break;
         } // end switch VDF method
         // let's get rid of blocks not fulfilling the criteria here to save memory.
         mpiGrid[cellID]->adjustSingleCellVelocityBlocks(popID, true);

         // In principle this could call _R or _V instead according to calculate_V_moments (unused at the moment)
         // But the relevant moments will get recomputed in other spots when needed.
         calculateCellMoments(mpiGrid[cellID], true, false, true);
      } // End of if for coupling interval, we skip this altogether
   }

   /**
    * NOTE: This function must initialize all particle species!
    * @param project
    */
   void Ionosphere::generateTemplateCell() {
      // WARNING not 0.0 here or the dipole() function fails miserably.
      templateCell.sysBoundaryFlag = this->getIndex();
      templateCell.sysBoundaryLayer = 1;
      templateCell.parameters[CellParams::XCRD] = 1.0;
      templateCell.parameters[CellParams::YCRD] = 1.0;
      templateCell.parameters[CellParams::ZCRD] = 1.0;
      templateCell.parameters[CellParams::DX] = 1;
      templateCell.parameters[CellParams::DY] = 1;
      templateCell.parameters[CellParams::DZ] = 1;

      Real initRho, initT, initV0X, initV0Y, initV0Z;
      // Loop over particle species
      for (uint popID = 0; popID < getObjectWrapper().particleSpecies.size(); ++popID) {
         templateCell.clear(popID, false); // clear, do not de-allocate memory
         const IonosphereSpeciesParameters& sP = this->speciesParams[popID];
         const Real mass = getObjectWrapper().particleSpecies[popID].mass;
         initRho = sP.rho;
         initT = sP.T;
         initV0X = 0;
         initV0Y = 0;
         initV0Z = 0;

         // Find list of blocks to initialize.
         const uint nRequested = SBC::findMaxwellianBlocksToInitialize(popID, templateCell, initRho, initT, initV0X, initV0Y, initV0Z);
         // stores in vmesh->getGrid() (localToGlobalMap)
         // with count in cell.get_population(popID).N_blocks

         // Resize and populate mesh
         templateCell.prepare_to_receive_blocks(popID);

         // Set the reservation value (capacity is increased in add_velocity_blocks
         // const Realf minValue = templateCell.getVelocityBlockMinValue(popID);

         // fills v-space into target

#ifdef USE_GPU
         vmesh::VelocityMesh* vmesh = templateCell.dev_get_velocity_mesh(popID);
         vmesh::VelocityBlockContainer* VBC = templateCell.dev_get_velocity_blocks(popID);
#else
         vmesh::VelocityMesh* vmesh = templateCell.get_velocity_mesh(popID);
         vmesh::VelocityBlockContainer* VBC = templateCell.get_velocity_blocks(popID);
#endif
         // Loop over blocks
         Realf rhosum = 0;
         arch::parallel_reduce<arch::null>(
             {WID, WID, WID, nRequested},
             ARCH_LOOP_LAMBDA(const uint i, const uint j, const uint k, const uint initIndex, Realf* lsum) {
                vmesh::GlobalID* GIDlist = vmesh->getGrid()->data();
                Realf* bufferData = VBC->getData();
                const vmesh::GlobalID blockGID = GIDlist[initIndex];
                // Calculate parameters for new block
                Real blockCoords[6];
                vmesh->getBlockInfo(blockGID, &blockCoords[0]);
                creal vxBlock = blockCoords[0];
                creal vyBlock = blockCoords[1];
                creal vzBlock = blockCoords[2];
                creal dvxCell = blockCoords[3];
                creal dvyCell = blockCoords[4];
                creal dvzCell = blockCoords[5];
                ARCH_INNER_BODY(i, j, k, initIndex, lsum) {
                   creal vx = vxBlock + (i + 0.5) * dvxCell - initV0X;
                   creal vy = vyBlock + (j + 0.5) * dvyCell - initV0Y;
                   creal vz = vzBlock + (k + 0.5) * dvzCell - initV0Z;
                   const Realf value = projects::MaxwellianPhaseSpaceDensity(vx, vy, vz, initT, initRho, mass);
                   bufferData[initIndex * WID3 + k * WID2 + j * WID + i] = value;
                   // lsum[0] += value;
                };
             },
             rhosum);

#ifdef USE_GPU
         // Set and apply the reservation value
         templateCell.setReservation(popID, nRequested, true); // Force to this value
         templateCell.applyReservation(popID);
#endif

         // let's get rid of blocks not fulfilling the criteria here to save memory.
         templateCell.adjustSingleCellVelocityBlocks(popID, true);
      } // for-loop over particle species

      calculateCellMoments(&templateCell, true, false, true);

      // WARNING Time-independence assumed here. Normal moments computed in setProjectCell
      templateCell.parameters[CellParams::RHOM_R] = templateCell.parameters[CellParams::RHOM];
      templateCell.parameters[CellParams::VX_R] = templateCell.parameters[CellParams::VX];
      templateCell.parameters[CellParams::VY_R] = templateCell.parameters[CellParams::VY];
      templateCell.parameters[CellParams::VZ_R] = templateCell.parameters[CellParams::VZ];
      templateCell.parameters[CellParams::RHOQ_R] = templateCell.parameters[CellParams::RHOQ];
      templateCell.parameters[CellParams::P_11_R] = templateCell.parameters[CellParams::P_11];
      templateCell.parameters[CellParams::P_22_R] = templateCell.parameters[CellParams::P_22];
      templateCell.parameters[CellParams::P_33_R] = templateCell.parameters[CellParams::P_33];
      templateCell.parameters[CellParams::RHOM_V] = templateCell.parameters[CellParams::RHOM];
      templateCell.parameters[CellParams::VX_V] = templateCell.parameters[CellParams::VX];
      templateCell.parameters[CellParams::VY_V] = templateCell.parameters[CellParams::VY];
      templateCell.parameters[CellParams::VZ_V] = templateCell.parameters[CellParams::VZ];
      templateCell.parameters[CellParams::RHOQ_V] = templateCell.parameters[CellParams::RHOQ];
      templateCell.parameters[CellParams::P_11_V] = templateCell.parameters[CellParams::P_11];
      templateCell.parameters[CellParams::P_22_V] = templateCell.parameters[CellParams::P_22];
      templateCell.parameters[CellParams::P_33_V] = templateCell.parameters[CellParams::P_33];
   }

   void Ionosphere::setCellFromTemplate(SpatialCell* cell, const uint popID) {
      copyCellData(&templateCell, cell, false, popID, true); // copy also vdf, _V
      copyCellData(&templateCell, cell, true, popID, false); // don't copy vdf again but copy _R now
#ifdef USE_GPU
      cell->setReservation(popID, templateCell.getReservation(popID));
#endif
   }

   std::string Ionosphere::getName() const { return "Ionosphere"; }
   void Ionosphere::getFaces(bool* faces) {}

   void Ionosphere::updateState(dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid, fsgrids::technicalspan technical, FieldSolverGrid& fsgrid, fsgrids::perbspan perb, fsgrids::bgbspan bgb, creal t) {}

   uint Ionosphere::getIndex() const { return sysboundarytype::IONOSPHERE; }
} // namespace SBC
