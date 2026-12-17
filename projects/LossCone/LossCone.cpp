/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * 2017-2026 University of Helsinki
 * Copyright 2025 CSC - IT Center for Science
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
#include <cmath>

#include "../../common.h"
#include "../../readparameters.h"
#include "../../object_wrapper.h"
#include "../../backgroundfield/backgroundfield.h"
#include "../../backgroundfield/constantfield.hpp"

#include "LossCone.h"
#include "../../parameters.h"

using namespace spatial_cell;

Real projects::LossCone::rndRho, projects::LossCone::rndVel[3];


namespace projects {
   LossCone::LossCone(): TriAxisSearch() { }
   LossCone::~LossCone() {
      for (LossConeSpeciesParameters* sP : speciesParamsRead) {
         delete sP;
      }
   }
   bool LossCone::initialize(void) {return Project::initialize();}

   void LossCone::addParameters() {
      typedef Readparameters RP;
      RP::add<Real>("LossCone.BX0", "Background field value (T)",this->BX0,1.0e-9);
      RP::add<Real>("LossCone.BY0", "Background field value (T)",this->BY0,2.0e-9);
      RP::add<Real>("LossCone.BZ0", "Background field value (T)",this->BZ0,3.0e-9);
      RP::add<Real>("LossCone.magXPertAbsAmp", "Amplitude of the magnetic perturbation along x",this->magXPertAbsAmp,1.0e-9);
      RP::add<Real>("LossCone.magYPertAbsAmp", "Amplitude of the magnetic perturbation along y",this->magYPertAbsAmp,1.0e-9);
      RP::add<Real>("LossCone.magZPertAbsAmp", "Amplitude of the magnetic perturbation along z",this->magZPertAbsAmp,1.0e-9);

      // Per-population parameters
      for(uint i=0; i< getObjectWrapper().particleSpecies.size(); i++) {
         const std::string& pop = getObjectWrapper().particleSpecies[i].name;

         LossConeSpeciesParameters* sP=new LossConeSpeciesParameters();
    
         speciesParamsRead.push_back(sP);
         RP::add<Real>(pop + "_LossCone.rho", "Number density (m^-3)",sP->DENSITY,1.0e7);
         RP::add<Real>(pop + "_LossCone.TemperatureX", "Temperature (K)",sP->TEMPERATUREX,2.0e6);
         RP::add<Real>(pop + "_LossCone.TemperatureY", "Temperature (K)",sP->TEMPERATUREY,2.0e6);
         RP::add<Real>(pop + "_LossCone.TemperatureZ", "Temperature (K)",sP->TEMPERATUREZ,2.0e6);
         RP::add<Real>(pop + "_LossCone.densityPertRelAmp", "Amplitude factor of the density perturbation",sP->densityPertRelAmp,0.1);
         RP::add<Real>(pop + "_LossCone.VX0", "Initial bulk velocity in x-direction",sP->V0[0],0.0);
         RP::add<Real>(pop + "_LossCone.VY0", "Initial bulk velocity in y-direction",sP->V0[1],0.0);
         RP::add<Real>(pop + "_LossCone.VZ0", "Initial bulk velocity in z-direction",sP->V0[2],0.0);
         RP::add<Real>(pop + "_LossCone.velocityPertAbsAmp", "Amplitude of the velocity perturbation",sP->velocityPertAbsAmp,1.0e6);
         RP::add<Real>(pop + "_LossCone.muLimit", "Cutoff value for pitch-cosine mu positive and negative)",sP->muLimit,0.5);
      }
   }

   void LossCone::getParameters() {
      for(uint i=0; i< getObjectWrapper().particleSpecies.size(); i++) {
         LossConeSpeciesParameters* sP=speciesParamsRead.at(i);
         speciesParams.push_back(*sP);
      }
   }

   Realf LossCone::fillPhaseSpace(spatial_cell::SpatialCell *cell,
                                       const uint popID,
                                       const uint nRequested
      ) const {
      const LossConeSpeciesParameters& sP = speciesParams[popID];
      // Fetch spatial cell center coordinates
      // const Real x  = cell->parameters[CellParams::XCRD] + 0.5*cell->parameters[CellParams::DX];
      // const Real y  = cell->parameters[CellParams::YCRD] + 0.5*cell->parameters[CellParams::DY];
      // const Real z  = cell->parameters[CellParams::ZCRD] + 0.5*cell->parameters[CellParams::DZ];

      const Real mass = getObjectWrapper().particleSpecies[popID].mass;
      const Real initRho = sP.DENSITY * (1.0 + sP.densityPertRelAmp * (0.5 - rndRho));
      const Real initTx = sP.TEMPERATUREX;
      const Real initTy = sP.TEMPERATUREY;
      const Real initTz = sP.TEMPERATUREZ;
      const Real initV0X = sP.V0[0] + sP.velocityPertAbsAmp * (0.5 - rndVel[0] );
      const Real initV0Y = sP.V0[1] + sP.velocityPertAbsAmp * (0.5 - rndVel[1] );
      const Real initV0Z = sP.V0[2] + sP.velocityPertAbsAmp * (0.5 - rndVel[2] );
      const Real muLimit = abs(sP.muLimit);

      #ifdef USE_GPU
      vmesh::VelocityMesh *vmesh = cell->dev_get_velocity_mesh(popID);
      vmesh::VelocityBlockContainer* VBC = cell->dev_get_velocity_blocks(popID);
      #else
      vmesh::VelocityMesh *vmesh = cell->get_velocity_mesh(popID);
      vmesh::VelocityBlockContainer* VBC = cell->get_velocity_blocks(popID);
      #endif
      // Loop over blocks
      Realf rhosum = 0;
      arch::parallel_reduce<arch::null>(
         {WID, WID, WID, nRequested},
         ARCH_LOOP_LAMBDA (const uint i, const uint j, const uint k, const uint initIndex, Realf *lsum ) {
            vmesh::GlobalID *GIDlist = vmesh->getGrid()->data();
            Realf* bufferData = VBC->getData();
            const vmesh::GlobalID blockGID = GIDlist[initIndex];
            // Calculate parameters for new block
            Real blockCoords[6];
            vmesh->getBlockInfo(blockGID,&blockCoords[0]);
            creal vxBlock = blockCoords[0];
            creal vyBlock = blockCoords[1];
            creal vzBlock = blockCoords[2];
            creal dvxCell = blockCoords[3];
            creal dvyCell = blockCoords[4];
            creal dvzCell = blockCoords[5];
            ARCH_INNER_BODY(i, j, k, initIndex, lsum) {
               creal vx = vxBlock + (i+0.5)*dvxCell - initV0X;
               creal vy = vyBlock + (j+0.5)*dvyCell - initV0Y;
               creal vz = vzBlock + (k+0.5)*dvzCell - initV0Z;

               // TODO: Use Eigen vectors, get magnetic field as well and calculate components from that
               Real vpara = vx;
               // Real vperp = sqrt(vy*vy + vz*vz);
               Real modv = sqrt(vx*vx + vy*vy + vz*vz);
               Real mu    = vpara / modv;

               Real value = 0;
               // Only fill outside losscone
               if (mu > -muLimit && mu < muLimit) {
                  value += TriMaxwellianPhaseSpaceDensity(vx,vy,vz,initTx,initTy,initTz,initRho,mass);
               }
               bufferData[initIndex*WID3 + k*WID2 + j*WID + i] = value;
               //lsum[0] += value;
            };
         }, rhosum);
      return rhosum;
   }

   /* Evaluates local SpatialCell properties for the project and population,
      then evaluates the phase-space density at the given coordinates.
      Used as a probe for projectTriAxisSearch.
   */
   Realf LossCone::probePhaseSpace(spatial_cell::SpatialCell *cell,
                                        const uint popID,
                                        Real vx_in, Real vy_in, Real vz_in
      ) const {
      const LossConeSpeciesParameters& sP = speciesParams[popID];
      // Fetch spatial cell center coordinates
      // const Real x  = cell->parameters[CellParams::XCRD] + 0.5*cell->parameters[CellParams::DX];
      // const Real y  = cell->parameters[CellParams::YCRD] + 0.5*cell->parameters[CellParams::DY];
      // const Real z  = cell->parameters[CellParams::ZCRD] + 0.5*cell->parameters[CellParams::DZ];

      const Real mass = getObjectWrapper().particleSpecies[popID].mass;
      const Real initRho = sP.DENSITY * (1.0 + sP.densityPertRelAmp * (0.5 - rndRho));
      const Real initTx = sP.TEMPERATUREX;
      const Real initTy = sP.TEMPERATUREY;
      const Real initTz = sP.TEMPERATUREZ;
      const Real initV0X = sP.V0[0] + sP.velocityPertAbsAmp * (0.5 - rndVel[0] );
      const Real initV0Y = sP.V0[1] + sP.velocityPertAbsAmp * (0.5 - rndVel[1] );
      const Real initV0Z = sP.V0[2] + sP.velocityPertAbsAmp * (0.5 - rndVel[2] );
      const Real muLimit = abs(sP.muLimit);
      creal vx = vx_in - initV0X;
      creal vy = vy_in - initV0Y;
      creal vz = vz_in - initV0Z;

      // Probe function should not account for mu Limit
      Real value = TriMaxwellianPhaseSpaceDensity(vx,vy,vz,initTx,initTy,initTz,initRho,mass);
      return value;
   }

   void LossCone::calcCellParameters(spatial_cell::SpatialCell* cell,creal& t) {
      Real* cellParams = cell->get_cell_parameters();
      creal x = cellParams[CellParams::XCRD];
      creal dx = cellParams[CellParams::DX];
      creal y = cellParams[CellParams::YCRD];
      creal dy = cellParams[CellParams::DY];
      creal z = cellParams[CellParams::ZCRD];
      creal dz = cellParams[CellParams::DZ];

      CellID cellID = (int) ((x - Parameters::xmin) / dx) +
         (int) ((y - Parameters::ymin) / dy) * Parameters::xcells_ini +
         (int) ((z - Parameters::zmin) / dz) * Parameters::xcells_ini * Parameters::ycells_ini;

      std::default_random_engine rndState;
      setRandomCellSeed(cell,rndState);

      this->rndRho=getRandomNumber(rndState);

      this->rndVel[0]=getRandomNumber(rndState);
      this->rndVel[1]=getRandomNumber(rndState);
      this->rndVel[2]=getRandomNumber(rndState);
   }

   void LossCone::setProjectBField(
      fsgrids::perbspan perb,
      fsgrids::bgbspan bgb,
      fsgrids::technicalspan technical,
      FieldSolverGrid& fsgrid
   ) {
      ConstantField bgField;
      bgField.initialize(this->BX0,
                         this->BY0,
                         this->BZ0);

      setBackgroundField(bgField, bgb, technical, fsgrid);

      if(!P::isRestart) {
         // local copies for lambda capture
         const auto magXPertAbsAmp_l = this->magXPertAbsAmp;
         const auto magYPertAbsAmp_l = this->magYPertAbsAmp;
         const auto magZPertAbsAmp_l = this->magZPertAbsAmp;
         const auto seed = this->seed;

         fsgrid.parallel_for([](int timerId) -> phiprof::Timer { return phiprof::Timer{timerId}; },
                             phiprof::initializeTimer("setProjectBField"), technical,
                             [=](const fsgrid::Coordinates &coordinates, const fsgrid::FsStencil& stencil, cuint sysBoundaryFlag, cuint sysBoundaryLayer) {
            auto& cell = perb[stencil.ooo()];

            const auto seedmodifier = coordinates.globalIDFromLocalCoordinates(stencil.i, stencil.j, stencil.k);
            std::default_random_engine rndState_l;
            rndState_l.seed(seed+seedmodifier);
            Real rndBuffer[3];
            rndBuffer[0] = std::uniform_real_distribution<>(-0.5,0.5)(rndState_l);
            rndBuffer[1] = std::uniform_real_distribution<>(-0.5,0.5)(rndState_l);
            rndBuffer[2] = std::uniform_real_distribution<>(-0.5,0.5)(rndState_l);

            cell[fsgrids::bfield::PERBX] = magXPertAbsAmp_l * rndBuffer[0];
            cell[fsgrids::bfield::PERBY] = magYPertAbsAmp_l * rndBuffer[1];
            cell[fsgrids::bfield::PERBZ] = magZPertAbsAmp_l * rndBuffer[2];

         });
      }
   }

   std::vector<std::array<Real, 3> > LossCone::getV0(
      creal x,
      creal y,
      creal z,
      const uint popID
   ) const {
      std::array<Real, 3> V0 {{0.0, 0.0, 0.0}};
      std::vector<std::array<Real, 3> > centerPoints;
      centerPoints.push_back(V0);
      return centerPoints;
   }

} // namespace projects
