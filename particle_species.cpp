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
#include <cstdlib>
#include <iostream>

#include "particle_species.h"

using namespace std;

species::Species::Species() { }

species::Species::Species(const Species& other) :
   name {other.name}, mass_units {other.mass_units}, charge {other.charge}, mass {other.mass}, sparseMinValue {other.sparseMinValue}, velocityMesh {other.velocityMesh}, RefinementLevel {other.RefinementLevel}, MaxRefinementLevel {other.MaxRefinementLevel}, CriteriaMethod {other.CriteriaMethod}, CriteriaValue {other.CriteriaValue} {}

species::Species::~Species() { }
