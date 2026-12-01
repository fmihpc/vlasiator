/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2017-2024 University of Helsinki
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

#ifndef FLOWTHROUGH_H
#define FLOWTHROUGH_H

#include <array>
#include <vector>

#include "../../definitions.h"
#include "../projectTriAxisSearch.h"

namespace projects {

   struct FlowthroughSpeciesParameters {
      Real rho;
      Real rhoBase;
      Real T;
      Real V0[3];
   };

   class Flowthrough: public TriAxisSearch {
    public:
      Flowthrough();
      virtual ~Flowthrough();

      virtual bool initialize(void) override;
      virtual void addParameters(void) override;
      virtual void getParameters(void) override;
      virtual void setProjectBField(
         fsgrids::perbspan perb,
         fsgrids::bgbspan bgb,
         fsgrids::technicalspan technical, FieldSolverGrid& fsgrid
      ) override;

      virtual bool rescalesDensity(const uint popID) const override {
         return this->rescaleDensityFlag;
      };
      virtual Real getCorrectNumberDensity(spatial_cell::SpatialCell* cell, const uint popID) const override;

      virtual Realf fillPhaseSpace(spatial_cell::SpatialCell* cell,
                                   const spatial_cell::PopIndex& popID,
                                   const uint nRequested) const override;
      virtual Realf probePhaseSpace(spatial_cell::SpatialCell* cell,
                                    const uint popID,
                                    Real vx_in, Real vy_in, Real vz_in) const override;
      virtual void calcCellParameters(spatial_cell::SpatialCell* cell, creal& t) override;
      virtual std::vector<std::array<Real, 3>> getV0(creal x, creal y, creal z, const uint popID) const override;

      bool emptyBox;               /**< If true, then the simulation domain is empty initially
                                    * and matter will flow in only through the boundaries.*/

      Real densityWidth;
      string densityModelString;
      bool rescaleDensityFlag;
      Real Bx;
      Real By;
      Real Bz;
      std::vector<FlowthroughSpeciesParameters> speciesParams;
      std::vector<FlowthroughSpeciesParameters*> speciesParamsRead;
   }; // class Flowthrough
} // namespace projects

#endif
