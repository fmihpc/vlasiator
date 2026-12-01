/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2017 University of Helsinki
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

#ifndef HARRIS_H
#define HARRIS_H

#include "../../definitions.h"
#include "../projectTriAxisSearch.h"

namespace projects {

   struct HarrisSpeciesParameters {
      Real TEMPERATURE;
      Real DENSITY;
   };

   class Harris: public TriAxisSearch {
   public:
      Harris();
      virtual ~Harris();

      virtual bool initialize(void) override;
      virtual void addParameters(void) override;
      virtual void getParameters(void) override;
      virtual void calcCellParameters(spatial_cell::SpatialCell* cell, creal& t) override;
      virtual void setProjectBField(fsgrids::perbspan perb,
                                    fsgrids::bgbspan bgb,
                                    fsgrids::technicalspan technical, FieldSolverGrid& fsgrid) override;

      virtual Realf fillPhaseSpace(spatial_cell::SpatialCell* cell, const spatial_cell::PopIndex& popID,
                                   const uint nRequested) const override;
      virtual Realf probePhaseSpace(spatial_cell::SpatialCell* cell, const uint popID, Real vx_in, Real vy_in,
                                    Real vz_in) const override;
      virtual std::vector<std::array<Real, 3>> getV0(creal x, creal y, creal z, const uint popID) const override;

      Real SCA_LAMBDA;
      Real BX0, BY0, BZ0;
      std::vector<HarrisSpeciesParameters> speciesParams;
      std::vector<HarrisSpeciesParameters*> speciesParamsRead;

   }; // class Harris
} // namespace Harris

#endif
