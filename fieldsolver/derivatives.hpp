/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2020 University of Helsinki
 * Copyright 2025 CSC - IT Center for Science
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

#ifndef DERIVATIVES_HPP
#define DERIVATIVES_HPP

#include <dccrg.hpp>
#include <dccrg_cartesian_geometry.hpp>

#include "../definitions.h"
#include "../common.h"
#include "../spatial_cells/spatial_cell_wrapper.hpp"
//#include "../spatial_cells/spatial_cell_wrapper.hpp"


void calculateDerivativesSimple(fsgrids::perbspan perb,
                                fsgrids::momentsspan moments,
                                fsgrids::dperbspan dperb,
                                fsgrids::dmomentsspan dmoments,
                                fsgrids::technicalspan technical, FieldSolverGrid &fsgrid,
                                const bool doMoments);

void calculateBVOLDerivativesSimple(fsgrids::volspan vol,
                                    fsgrids::technicalspan technical, FieldSolverGrid &fsgrid);

void calculateCurvatureSimple(fsgrids::volspan vol,
                              fsgrids::constbgbspan bgb,
                              fsgrids::technicalspan technical, FieldSolverGrid &fsgrid);

void calculateScaledDeltasSimple(dccrg::Dccrg<spatial_cell::SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid);

#endif
