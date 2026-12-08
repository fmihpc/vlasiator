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

#ifndef ALFVEN_H
#define ALFVEN_H

#include "../../definitions.h"
#include "../project.h"

namespace projects {

   struct AlfvenSpeciesParameters {
      Real rho;
      Real T;
      Real A_VEL;
   };

   class Alfven: public Project {
    public:
      Alfven();
      virtual ~Alfven();
      
      virtual bool initialize(void) override;
      virtual void addParameters(void) override;
      virtual void getParameters(void) override;
      virtual void setProjectBField(
         fsgrids::perbspan perb,
         fsgrids::bgbspan bgb,
         fsgrids::technicalspan technical, FieldSolverGrid &fsgrid
      ) override;

      virtual Realf fillPhaseSpace(spatial_cell::SpatialCell *cell,
                                  const uint popID,
                                  const uint nRequested) const override;
      virtual void calcCellParameters(spatial_cell::SpatialCell* cell,creal& t) override;
      
      Real B0;
      Real Bx_guiding;
      Real By_guiding;
      Real Bz_guiding;
      Real ALPHA;
      Real ALPHAPLUS;
      Real WAVELENGTH;
      Real A_MAG;
      std::vector<AlfvenSpeciesParameters> speciesParams;
      std::vector<AlfvenSpeciesParameters*> speciesParamsRead;
   } ; // class Alfven
} // namespace projects

#endif
