/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2024-2026 University of Helsinki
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

#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <cmath>

#include "../../common.h"
#include "../../readparameters.h"
#include "../../object_wrapper.h"
#include "../../velocity_mesh_parameters.h"
#include "../../backgroundfield/backgroundfield.h"
#include "../../backgroundfield/constantfield.hpp"
#include "verificationLarmor.h"

using namespace std;
using namespace spatial_cell;

namespace projects {
   verificationLarmor::verificationLarmor(): Project() { }
   verificationLarmor::~verificationLarmor() { }
   bool verificationLarmor::initialize(void) {return Project::initialize();}

   void verificationLarmor::addParameters() {
      typedef Readparameters RP;
      RP::add<Real>("VerificationLarmor.BX0", "Background field value (T)",this->BX0,0.0);
      RP::add<Real>("VerificationLarmor.BY0", "Background field value (T)",this->BY0,0.0);
      RP::add<Real>("VerificationLarmor.BZ0", "Background field value (T)",this->BZ0,0.0);
      RP::add<Real>("VerificationLarmor.VX0", "Bulk velocity in x",this->VX0,0.0);
      RP::add<Real>("VerificationLarmor.VY0", "Bulk velocity in y",this->VY0,0.0);
      RP::add<Real>("VerificationLarmor.VZ0", "Bulk velocity in z",this->VZ0,0.0);
      RP::add<Real>("VerificationLarmor.X0", "Initial Position",this->X0,0.0);
      RP::add<Real>("VerificationLarmor.Y0", "Initial Position",this->Y0,0.0);
      RP::add<Real>("VerificationLarmor.Z0", "Initial Position",this->Z0,0.0);
      RP::add<Real>("VerificationLarmor.rho", "Number density (m^-3)",this->DENSITY,1.0e7);
   }

   void verificationLarmor::getParameters() {
      // Project::getParameters();
      typedef Readparameters RP;

      if(getObjectWrapper().particleSpecies.size() > 1) {
         std::cerr << "The selected project does not support multiple particle populations! Aborting in " << __FILE__ << " line " << __LINE__ << std::endl;
         abort();
      }
   }

   Realf verificationLarmor::fillPhaseSpace(spatial_cell::SpatialCell *cell,
                                       const spatial_cell::PopIndex& popID,
                                       const uint nRequested
      ) const {
      // Fetch spatial cell low corner coordinates
      const Real x  = cell->parameters[CellParams::XCRD];
      const Real dx = cell->parameters[CellParams::DX];
      const Real y  = cell->parameters[CellParams::YCRD];
      const Real dy = cell->parameters[CellParams::DY];
      const Real z  = cell->parameters[CellParams::ZCRD];
      const Real dz = cell->parameters[CellParams::DZ];
      const Real mass = getObjectWrapper().particleSpecies[popID.species].mass;
      Real initRho = this->DENSITY;

      // NOTE: This fill function does not have a GPU-supported version.
      vmesh::VelocityMesh *vmesh = cell->get_velocity_mesh(popID);
      vmesh::VelocityBlockContainer* VBC = cell->get_velocity_blocks(popID);
      vmesh::GlobalID *GIDlist = vmesh->getGrid()->data();
      Realf* bufferData = VBC->getData();

      // Values are only set in cell at X0,Y0,Z0. Otherwise return empty.
      if (fabs(x-this->X0)>=dx ||
          fabs(y-this->Y0)>=dy ||
          fabs(z-this->Z0)>=dz) {
         std::memset(bufferData, 0, nRequested*WID3*sizeof(Realf));
         return 0;
      }

      static bool isSet=false;
      //static variables should be threadprivate
      #pragma omp threadprivate(isSet)

      // Loop over blocks
      Realf rhosum = 0;
      for (uint blockLID=0; blockLID<nRequested; ++blockLID) {
         vmesh::GlobalID blockGID = GIDlist[blockLID];
         // Calculate parameters for block
         Real blockCoords[6];
         vmesh->getBlockInfo(blockGID,&blockCoords[0]);
         creal vxBlock = blockCoords[0];
         creal vyBlock = blockCoords[1];
         creal vzBlock = blockCoords[2];
         creal dvxCell = blockCoords[3];
         creal dvyCell = blockCoords[4];
         creal dvzCell = blockCoords[5];
         for (uint kc=0; kc<WID; ++kc) {
            for (uint jc=0; jc<WID; ++jc) {
               for (uint ic=0; ic<WID; ++ic) {
                  creal vx = vxBlock + (ic+0.5)*dvxCell - this->VX0;
                  creal vy = vyBlock + (jc+0.5)*dvyCell - this->VY0;
                  creal vz = vzBlock + (kc+0.5)*dvzCell - this->VZ0;
                  Realf value=0;
                  if (isSet) {
                     continue;
                  }
                  if (fabs(vx)<dvxCell &&
                      fabs(vy)<dvyCell &&
                      fabs(vz)<dvzCell) {
                      isSet = true;
                      value = initRho/(dvxCell*dvyCell*dvzCell);
                  }
                  bufferData[blockLID*WID3 + kc*WID2 + jc*WID + ic] = value;
                  rhosum += value;
               }
            }
         }
      } // End loop over blocks
      return rhosum;
   }

   void verificationLarmor::calcCellParameters(spatial_cell::SpatialCell* cell,creal& t) { }

   void verificationLarmor::setProjectBField(fsgrids::perbspan perb,
                                             fsgrids::bgbspan bgb,
                                             fsgrids::technicalspan technical, FieldSolverGrid &fsgrid) {
      ConstantField bgField;
      bgField.initialize(this->BX0,
                         this->BY0,
                         this->BZ0);

      setBackgroundField(bgField, bgb, technical, fsgrid);
   }

} //namespace projects
