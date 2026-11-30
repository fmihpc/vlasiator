/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * Copyright 2019-2025 University of Helsinki
 * Copyright 2025 CSC - IT Center for Science
 *
 * For details of usage, see the COPYING file and read the "Rules of the Road"
 * at https://www.helsinki.fi/en/researchgroups/vlasiator
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.

 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.

 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#ifndef IOWRITE_H
#define IOWRITE_H
#include "grid.h"
#include "mpi.h"
#include <dccrg.hpp>
#include <dccrg_cartesian_geometry.hpp>
#include <string>
#include <vector>
#include <vlsv_writer.h>

#include "definitions.h"
#include "spatial_cells/spatial_cell_wrapper.hpp"
#include "datareduction/datareducer.h"

/*!

\brief Write out system into a vlsv file

\param mpiGrid     The DCCRG grid with spatial cells
\param dataReducer Contains datareductionoperators that are used to compute data that is added into file
\param index       Index to call the correct member of the various parameter vectors
\param writeGhosts Write ghost zones
*/
bool writeGrid(
   dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid,
   const FieldSolverData& fieldSolverData,
   fsgrids::consttechnicalspan technical,
   const std::string& versionInfo,
   const std::string& configInfo,
   DataReducer* dataReducer,
   const uint& index,
   const int& stripe,
   const bool writeGhosts,
   bool compress_vdfs=false
);

/*!

\brief Write out a restart of the simulation into a vlsv file. All block data in remote cells will be reset.

\param mpiGrid        The DCCRG grid with spatial cells
\param perBGrid       fsgrid with perturbed B
\param EGrid          fsgrid with E
\param EHallGrid      fsgrid with Hall term
\param EGradPeGrid    fsgrid with E grad(Pe) term
\param momentsGrid    fsgrid with moments
\param dPerBGrid      fsgrid with derivatives of perturbed B
\param dMomentsGrid   fsgrid with derivatives of moments
\param BgBGrid        fsgrid with background B
\param volGrid        fsgrid with volume fields
\param technicalGrid  fsgrid with technical info
\param versionInfo    version info string
\param configInfo     cfg file string
\param dataReducer    Contains datareductionoperators that are used to compute data that is added into file
\param name           File name prefix, file will be called "name.index.vlsv"
\param fileIndex      File index, file will be called "name.index.vlsv"
\param dateInFileName Write the date (restarts) or not (recovers)
\param stripe         lustre stripe count
*/
bool writeRestart(
   dccrg::Dccrg<SpatialCell, dccrg::Cartesian_Geometry>& mpiGrid,
   const FieldSolverData& fieldSolverData,
   fsgrids::consttechnicalspan technical,
   const std::string& versionInfo,
   const std::string& configInfo,
   DataReducer& dataReducer,
   const std::string& name,
   const uint& fileIndex,
   const bool dateInFileName,
   const int& stripe,
   bool compress_vdfs
);

/*!

\brief Write out simulation diagnostics into diagnostic.txt

@param mpiGrid   The DCCRG grid with spatial cells
@param dataReducer Contains datareductionoperators that are used to compute diagnostic data
*/
bool writeDiagnostic(const dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,DataReducer& dataReducer);

bool writeVelocitySpace(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
                        vlsv::Writer& vlsvWriter,int index,const std::vector<uint64_t>& cells);

bool writeVelocityDistributionData(vlsv::Writer& vlsvWriter,const dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
                                   const std::vector<uint64_t>& cells,MPI_Comm comm);

bool writeIonosphereGridMetadata(vlsv::Writer& vlsvWriter);
#endif
