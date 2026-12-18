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
#ifndef CPU_ACC_INTERSECTIONS_H
#define CPU_ACC_INTERSECTIONS_H

#include <Eigen/Core>

#include "../definitions.h"
#include "../spatial_cells/spatial_cell_wrapper.hpp"

Eigen::Matrix<Real,3,1> line_plane_intersection(const Eigen::Matrix<Real,3,1>& l_point,
                                                const Eigen::Matrix<Real,3,1>& l_direction,
                                                const Eigen::Matrix<Real,3,1>& p_point,
                                                const Eigen::Matrix<Real,3,1>& p_normal);

void compute_intersections_1st(
        const vmesh::VelocityMesh* vmesh,
        const Eigen::Transform<Real,3,Eigen::Affine>& bwd_transform,
        const Eigen::Transform<Real,3,Eigen::Affine>& fwd_transform,
        const uint dimension,
        Real& intersection,Real& intersection_di,
        Real& intersection_dj,Real& intersection_dk);

void compute_intersections_2nd(
        const vmesh::VelocityMesh* vmesh,
        const Eigen::Transform<Real,3,Eigen::Affine>& bwd_transform,
        const Eigen::Transform<Real,3,Eigen::Affine>& fwd_transform,
        const uint dimension,
        Real& intersection,Real& intersection_di,
        Real& intersection_dj,Real& intersection_dk);

void compute_intersections_3rd(
        const vmesh::VelocityMesh* vmesh,
        const Eigen::Transform<Real,3,Eigen::Affine>& bwd_transform,
        const Eigen::Transform<Real,3,Eigen::Affine>& fwd_transform,
        const uint dimension,
        Real& intersection,Real& intersection_di,
        Real& intersection_dj,Real& intersection_dk);

void compute_cell_intersections(
        spatial_cell::SpatialCell* spatial_cell,
        const uint popID,
        //const uint map_order,
        const std::vector<int>& dimOrder,
        const Real& dt,
        int intersections_id);

#endif
