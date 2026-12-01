/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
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


#ifndef DISTRIBUTIONS_H
#define DISTRIBUTIONS_H

#include "../../definitions.h"
#include "../projectTriAxisSearch.h"

namespace projects {
   class Distributions: public TriAxisSearch {
    public:
      Distributions();
      virtual ~Distributions();

      virtual bool initialize(void) override;
      virtual void addParameters(void) override;
      virtual void getParameters(void) override;
      virtual void setProjectBField(
         fsgrids::perbspan perb,
         fsgrids::bgbspan bgb,
         fsgrids::technicalspan technical, FieldSolverGrid &fsgrid
      ) override;

      virtual Realf fillPhaseSpace(spatial_cell::SpatialCell *cell,
                                  const spatial_cell::PopIndex& popID,
                                  const uint nRequested) const override;
      virtual Realf probePhaseSpace(spatial_cell::SpatialCell *cell,
                                    const uint popID,
                                    Real vx_in, Real vy_in, Real vz_in) const override;
      virtual void calcCellParameters(spatial_cell::SpatialCell* cell,creal& t) override;
      virtual std::vector<std::array<Real, 3> > getV0(
                                                      creal x,
                                                      creal y,
                                                      creal z,
                                                      const uint popID
                                                     ) const override;

      uint seed;
      Real rho[2];
      Real rhoRnd[2];
      Real Tx[2];
      Real Ty[2];
      Real Tz[2];
      Real Vx[2];
      Real Vy[2];
      Real Vz[2];
      Real Bx;
      Real By;
      Real Bz;
      Real dBx;
      Real dBy;
      Real dBz;
      Real magXPertAbsAmp;
      Real magYPertAbsAmp;
      Real magZPertAbsAmp;
      Real rhoPertAbsAmp[2];
      //          Real Vx1PertAbsAmp;
      //          Real Vy1PertAbsAmp;
      //          Real Vz1PertAbsAmp;
      //          Real Vx2PertAbsAmp;
      //          Real Vy2PertAbsAmp;
      //          Real Vz2PertAbsAmp;
      Real lambda;
   }; // class Distributions
} //  namespace projects



#endif
