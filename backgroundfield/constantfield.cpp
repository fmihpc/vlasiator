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
/*
Background magnetic field class of Vlasiator.
*/

#include <stdlib.h>
#include <math.h>
#include "constantfield.hpp"
#include "functions.hpp"


void ConstantField::initialize(const double Bx,const double By, const double Bz){
   _B[0]=Bx;
   _B[1]=By;
   _B[2]=Bz;
   _initialized=true;
}



double ConstantField::operator()( double x, double y, double z, coordinate component, unsigned int derivative, coordinate dcomponent) const {
   if(derivative == 0) {
      //Value of B
      return _B[component];
   } else {
      //all derivatives are zero
      return 0.0;
   }
}






