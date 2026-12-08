/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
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
#ifndef CPU_ACC_MAP_H
#define CPU_ACC_MAP_H
#include "../common.h"
#include "../spatial_cells/spatial_cell_wrapper.hpp"
#include "vec.h"

using namespace spatial_cell;

bool map_1d(SpatialCell* spatial_cell, const uint popID, vmesh::VelocityMesh* vmesh,
            vmesh::VelocityBlockContainer* blockContainer,
            Real intersection, Real intersection_di, Real intersection_dj, Real intersection_dk,
            const uint dimension, int timeclass);
#endif
