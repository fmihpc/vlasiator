/*
 * This file is part of Vlasiator.
 * Copyright 2010-2016 Finnish Meteorological Institute
 * 2017 CSC - IT center for Science
 *
 * For details of usage, see the COPYING file and read the "Rules of the Road"
 * at http://www.physics.helsinki.fi/vlasiator/
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 */

#include <cmath>
#include <algorithm>
#include <utility>

#include "vec.h"
#include "../object_wrapper.h"
#include "cpu_acc_sort_blocks.hpp"
#include "cpu_acc_load_blocks.hpp"
#include "cpu_1d_pqm.hpp"
//#include "cpu_1d_ppm.hpp"
#include "cpu_1d_ppm_nonuniform.hpp"
//#include "cpu_1d_ppm_nonuniform_conserving.hpp"
#include "cpu_1d_plm.hpp"
#include "cpu_acc_map.hpp"
#include "cpu_acc_intersections.hpp"
#include "../spatial_cells/velocity_mesh_cpu.h"

#include <iomanip>

using namespace std;
using namespace spatial_cell;
/** Attempt to add the given velocity block to the given velocity mesh.
 * If the block was added to the mesh, its data is set to zero values and
 * velocity block parameters are calculated.
 * @param blockGID Global ID of the added velocity block.
 * @param vmesh Velocity mesh where the block is added.
 * @param blockContainer Velocity block data container.
 * @return Local ID of the added block. If the block was not added, the
 * local ID of the null velocity block is returned instead.*/
vmesh::LocalID addVelocityBlock(const vmesh::GlobalID& blockGID,
        vmesh::VelocityMesh* vmesh,
        vmesh::VelocityBlockContainer* blockContainer) {
    // Block insert will fail if the block already exists, or if
    // there are too many blocks in the velocity mesh.
    if (vmesh->push_back(blockGID) == false) {
        return vmesh::VelocityMesh::invalidLocalID();
    }

    // Insert velocity block data, this will set values to 0.
    const vmesh::LocalID newBlockLID = blockContainer->push_back_and_zero();

    #ifdef DEBUG_ACC
        bool ok = true;
        if (vmesh->size() != blockContainer->size()) {
           ok = false;
        }
        if (vmesh->getLocalID(blockGID) != newBlockLID) {
           ok = false;
        }
        if (ok == false) {
            stringstream ss;
            ss << "ERROR in acc: sizes " << vmesh->size() << ' ' << blockContainer->size() << endl;
            ss << "\t local IDs " << vmesh->getLocalID(blockGID) << " vs " << newBlockLID << endl;
            cerr << ss.str();
            exit(1);
        }
    #endif

    // Set block parameters:
    Real* parameters = blockContainer->getParameters(newBlockLID);
    vmesh->getBlockInfo(blockGID, parameters+BlockParams::VXCRD);
    return newBlockLID;
}

inline void swapBlockIndices(velocity_block_indices_t &blockIndices, const uint dimension){
   swapIndices(blockIndices, dimension);
}

// oh my god bruh
bool calculate_intersections (
   SpatialCell* spatial_cell,
   vmesh::GlobalID block,
   const uint popID,
   const uint map_order,
   const uint dimension,
   Realf& intersection, 
   Realf& intersection_di, 
   Realf& intersection_dj, 
   Realf& intersection_dk,
   int intersections_id
) {
   //phiprof::Timer timer {"calculate_intersections"};
   Population& pop = spatial_cell->get_population(popID);
   compute_cell_intersections(spatial_cell, block, popID, map_order, pop.subcycleDt, intersections_id);
   switch(dimension){
      case 0:
         intersection    = static_cast<Realf>(pop.intersection_x);
         intersection_di = static_cast<Realf>(pop.intersection_x_dk);
         intersection_dj = static_cast<Realf>(pop.intersection_x_dj);
         intersection_dk = static_cast<Realf>(pop.intersection_x_di);
         break;
      case 1:
         intersection    = static_cast<Realf>(pop.intersection_y);
         intersection_di = static_cast<Realf>(pop.intersection_y_di);
         intersection_dj = static_cast<Realf>(pop.intersection_y_dk);
         intersection_dk = static_cast<Realf>(pop.intersection_y_dj);
         break;
      case 2:
         intersection    = static_cast<Realf>(pop.intersection_z);
         intersection_di = static_cast<Realf>(pop.intersection_z_di);
         intersection_dj = static_cast<Realf>(pop.intersection_z_dj);
         intersection_dk = static_cast<Realf>(pop.intersection_z_dk);
         break;
   }

   return true;
}

/*
Real to_lagrangian(Real z, Real intersection)
{
   return z - intersection;
}
*/

// gk_ratio = dk/dv in this column
int to_indexK(Real z, Real intersection, Real gk_ratio, int dim, int meshID)
{
   //phiprof::Timer timer {"to_indexK"};
   // Old way
   // return (z - intersection) / (vmesh::getMeshWrapper()->at(meshID).getBlockDxFromIndex(0, dim) * gk_ratio);

   return vmesh::getMeshWrapper()->at(meshID).getBlockIndex(z, dim, intersection, gk_ratio);

   /*
   Real coord = to_lagrangian(z, intersection);

   for (uint32_t block = 0; block < vmesh::getMeshWrapper()->at(meshID).gridLength[dim]; ++block) {
      Real dk = vmesh::getMeshWrapper()->at(meshID).getBlockDxFromIndex(block, dim) * gk_ratio;
      coord -= dk;
      if (coord < 0) {
         return block;
      }
   }

   return vmesh::VelocityMesh::invalidGlobalID();
   */
}

/*
Vec to_lagrangian(Real z, Vec intersection) {
   return z - intersection;
}
*/

Vec to_lagrangian(Vec z, Vec intersection) {
   //phiprof::Timer timer {"to_lagrangian"};
   return z - intersection;
}

// Oh dear...
// These functions are probably slow as hell
// TODO vectorize these
Veci to_gk(Vec z, Vec intersection, Real gk_ratio, int dim, int meshID)
{
   //phiprof::Timer timer {"to_gk"};
   // Old way
   // return truncatei((z - intersection) / (vmesh::getMeshWrapper()->at(meshID).getCellDxFromIndex(0, dim) * gk_ratio));

   Veci rval = truncatei(z);
   for (uint32_t i = 0; i < intersection.size(); ++i) {
      rval.insert(i, vmesh::getMeshWrapper()->at(meshID).getCellIndex(z[i], dim, intersection[i], gk_ratio));
   }
   return rval;
}

Veci to_gk(Real z, Vec intersection, Real gk_ratio, int dim, int meshID)
{
   //phiprof::Timer timer {"to_gk"};
   // Old way
   // return truncatei((z - intersection) / (vmesh::getMeshWrapper()->at(meshID).getCellDxFromIndex(0, dim) * gk_ratio));

   Veci rval = truncatei(intersection);
   for (uint32_t i = 0; i < intersection.size(); ++i) {
      rval.insert(i, vmesh::getMeshWrapper()->at(meshID).getCellIndex(z, dim, intersection[i], gk_ratio));
   }
   return rval;
}

Vec gk_to_lagrangian(int gk, Vec intersection, Real gk_ratio, int dim, int meshID)
{
   //phiprof::Timer timer {"gk_to_lagrangian"};
   // Old way
   // return intersection + gk * (gk_ratio * vmesh::getMeshWrapper()->at(meshID).getCellDxFromIndex(0, dim));

   return vmesh::getMeshWrapper()->at(meshID).getCellCoordinate(gk, dim, intersection, gk_ratio);

   //Vec coords = intersection;
   //for (uint32_t i = 0; i < intersection.size(); ++i) {
   //   coords.insert(i, vmesh::getMeshWrapper()->at(meshID).getCellCoordinate(gk, dim, intersection[i], gk_ratio));
   //}
   //return coords;
}

Vec lagrangian_to_euler(Vec coords, int dim, int meshID) {
   //phiprof::Timer timer {"lagrangian_to_euler"};
   // Old way
   // return coords / vmesh::getMeshWrapper()->at(meshID).getCellDxFromIndex(0, dim);

   return vmesh::getMeshWrapper()->at(meshID).getCellIndex(coords, dim);

   //Vec rval = coords;
   //for (uint32_t i = 0; i < coords.size(); ++i) {
   //   rval.insert(i, vmesh::getMeshWrapper()->at(meshID).getCellIndex(coords[i], dim));
   //}
   //return rval;
}

//Vec get_source_dx(Vec euler_gk, int dim, int meshID) {
//   phiprof::Timer timer {"get_source_dx"};
//   Vec rval = euler_gk;
//   for (uint32_t i = 0; i < euler_gk.size(); ++i) {
//      rval.insert(i, vmesh::getMeshWrapper()->at(meshID).getCellDxFromIndex(euler_gk[i], dim)); // Floor should be correct here
//      //std::cerr << "source_dx[" << i << "] is " << rval[i] << "\n";
//   }
//   return rval;
//}

/*
   Here we map from the current time step grid, to a target grid which
   is the lagrangian departure grid (so the grid at timestep +dt,
   tracked backwards by -dt)

   TODO: parallelize with openMP over block-columns. If one also
   pre-creates new blocks in a separate loop first (serial operation),
   then the openmp parallization would scale well (better than over
   spatial cells), and would not need synchronization.

*/
bool map_1d(SpatialCell* spatial_cell,
            const uint popID,
            Real in_intersection, Real in_intersection_di, Real in_intersection_dj, Real in_intersection_dk,
            const uint map_order,
            const uint dimension) {
   no_subnormals(); // Needed by Agner's vectorclass

   Realf intersection {0.0};
   Realf intersection_di {0.0};
   Realf intersection_dj {0.0};
   Realf intersection_dk {0.0};

   Realf v_min;
   Realf is_temp;
   int max_v_length;
   uint block_indices_to_id[3] = {0, 0, 0}; /*< used when computing id of target block, 0 for compiler */
   uint cell_indices_to_id[3] = {0, 0, 0}; /*< used when computing id of target cell in block, 0 for compiler */

   vmesh::VelocityMesh* vmesh    = spatial_cell->get_velocity_mesh(popID);
   vmesh::VelocityBlockContainer* blockContainer = spatial_cell->get_velocity_blocks(popID);

   //nothing to do if no blocks
   if(vmesh->size() == 0) {
      return true;
   }

   v_min         = vmesh->getMeshMinLimits()[dimension];
   max_v_length  = vmesh->getGridLength()[dimension];

   switch (dimension) {
    case 0:
      /* i and k coordinates have been swapped*/

      /*swap intersection i and k coordinates*/
      // is_temp=intersection_di;
      // intersection_di=intersection_dk;
      // intersection_dk=is_temp;

      /*set values in array that is used to convert block indices to id using a dot product*/
      block_indices_to_id[0] = vmesh->getGridLength()[0]*vmesh->getGridLength()[1];
      block_indices_to_id[1] = vmesh->getGridLength()[0];
      block_indices_to_id[2] = 1;

      /*set values in array that is used to convert block indices to id using a dot product*/
      cell_indices_to_id[0]=WID2;
      cell_indices_to_id[1]=WID;
      cell_indices_to_id[2]=1;
      break;
    case 1:
      /* j and k coordinates have been swapped*/

      /*swap intersection j and k coordinates*/
      // is_temp=intersection_dj;
      // intersection_dj=intersection_dk;
      // intersection_dk=is_temp;

      /*set values in array that is used to convert block indices to id using a dot product*/
      block_indices_to_id[0]=1;
      block_indices_to_id[1] = vmesh->getGridLength()[0]*vmesh->getGridLength()[1];
      block_indices_to_id[2] = vmesh->getGridLength()[0];

      /*set values in array that is used to convert block indices to id using a dot product*/
      cell_indices_to_id[0]=1;
      cell_indices_to_id[1]=WID2;
      cell_indices_to_id[2]=WID;
      break;
    case 2:
      /*set values in array that is used to convert block indices to id using a dot product*/
      block_indices_to_id[0]=1;
      block_indices_to_id[1] = vmesh->getGridLength()[0];
      block_indices_to_id[2] = vmesh->getGridLength()[0]*vmesh->getGridLength()[1];

      // set values in array that is used to convert block indices to id using a dot product.
      cell_indices_to_id[0]=1;
      cell_indices_to_id[1]=WID;
      cell_indices_to_id[2]=WID2;
      break;
   }

   // sort blocks according to dimension, and divide them into columns
   vmesh::LocalID* blocks = new vmesh::LocalID[vmesh->size()];
   std::vector<uint> columnBlockOffsets;
   std::vector<uint> columnNumBlocks;
   std::vector<uint> setColumnOffsets;
   std::vector<uint> setNumColumns;
   std::vector<int> columnMinBlockK;
   std::vector<int> columnMaxBlockK;

   sortBlocklistByDimension(vmesh, dimension, blocks,
                            columnBlockOffsets, columnNumBlocks,
                            setColumnOffsets, setNumColumns);

   // loop over block column sets  (all columns along the dimension with the other dimensions being equal )

/*
     values array used to store column data The max size is the worst
     case scenario with every second block having content, creating up
     to ( MAX_BLOCKS_PER_DIM / 2 + 1) columns with each needing three
     blocks (two for padding)
*/
   Vec values[(3 * ( MAX_BLOCKS_PER_DIM / 2 + 1)) * WID3 / VECL];
   /*pointers to target block datas*/
   Realf *blockIndexToBlockData[MAX_BLOCKS_PER_DIM];
   bool isTargetBlock[MAX_BLOCKS_PER_DIM];
   bool isSourceBlock[MAX_BLOCKS_PER_DIM];

   for(uint setIndex=0; setIndex< setColumnOffsets.size(); ++setIndex) {
      //init
      for (uint blockK = 0; blockK < MAX_BLOCKS_PER_DIM; blockK++){
         blockIndexToBlockData[blockK] =  NULL;
         isTargetBlock[blockK] = false;
         isSourceBlock[blockK] = false;
      }

      //Load data into values array (this also zeroes the original data)
      uint valuesColumnOffset = 0; //offset to values array for data in a column in this set
      for(uint columnIndex = setColumnOffsets[setIndex]; columnIndex < setColumnOffsets[setIndex] + setNumColumns[setIndex] ; columnIndex ++){
         const vmesh::LocalID n_cblocks = columnNumBlocks[columnIndex];
         vmesh::GlobalID* cblocks = blocks + columnBlockOffsets[columnIndex]; //column blocks
         loadColumnBlockData(vmesh, blockContainer, cblocks, n_cblocks, dimension, values + valuesColumnOffset);
         valuesColumnOffset += (n_cblocks + 2) * (WID3/VECL); // there are WID3/VECL elements of type Vec per block
      }


      /*need x,y coordinate of this column set of blocks, take it from first
        block in first column*/
      velocity_block_indices_t setFirstBlockIndices;
      vmesh->getIndices(blocks[columnBlockOffsets[setColumnOffsets[setIndex]]],
                       setFirstBlockIndices[0], setFirstBlockIndices[1], setFirstBlockIndices[2]);
      swapBlockIndices(setFirstBlockIndices, dimension);
      /*compute the maximum starting point of the lagrangian (target) grid
        (base level) within the 4 corner cells in this
        block. Needed for computing maximum extent of target column*/

      // TODO: Assumed here: intersection calculators are linear operator, so lagrangian coordinate is dependent on eulerian coordinate instead of index
      // LGTM?
      calculate_intersections(spatial_cell, blocks[columnBlockOffsets[setColumnOffsets[setIndex]]], popID, map_order, dimension, intersection, intersection_di, intersection_dj, intersection_dk, 0);
      auto blockCoords {vmesh->getBlockCoordinates(blocks[columnBlockOffsets[setColumnOffsets[setIndex]]])};
      auto blockDv {vmesh->getCellSize(blocks[columnBlockOffsets[setColumnOffsets[setIndex]]])};
      auto vMin {vmesh->getMeshMinLimits()};
      swapIndices(blockCoords, dimension);
      swapIndices(blockDv, dimension);
      swapIndices(vMin, dimension);

      Realf intersection_di_global {(blockCoords[0] - vMin[0]) * intersection_di / blockDv[0]};
      Realf intersection_dj_global {(blockCoords[1] - vMin[1]) * intersection_dj / blockDv[1]};

      Realf max_intersectionMin = 0;
      max_intersectionMin =  std::max(max_intersectionMin, (WID - 1) * intersection_dj);
      max_intersectionMin =  std::max(max_intersectionMin, (WID - 1) * intersection_di);
      max_intersectionMin =  std::max(max_intersectionMin, (WID - 1) * (intersection_di + intersection_dj));
      max_intersectionMin += intersection + intersection_di_global + intersection_dj_global;

      Realf min_intersectionMin = 0;
      min_intersectionMin =  std::min(min_intersectionMin, (WID - 1) * intersection_dj);
      min_intersectionMin =  std::min(min_intersectionMin, (WID - 1) * intersection_di);
      min_intersectionMin =  std::min(min_intersectionMin, (WID - 1) * (intersection_di + intersection_dj));
      min_intersectionMin += intersection + intersection_di_global + intersection_dj_global;

      // std::cerr << "Dim << " << dimension << ", old base: " << intersection + (setFirstBlockIndices[0] * WID) * intersection_di + (setFirstBlockIndices[1] * WID) * intersection_dj << ", new base: " << intersection + intersection_di_global + intersection_dj_global << "\n";

      //now, record which blocks are target blocks
      for(uint columnIndex = setColumnOffsets[setIndex]; columnIndex < setColumnOffsets[setIndex] + setNumColumns[setIndex]; ++columnIndex){
         //phiprof::Timer recordTimer {"record_target_blocks"};
         const vmesh::LocalID n_cblocks = columnNumBlocks[columnIndex];
         vmesh::GlobalID* cblocks = blocks + columnBlockOffsets[columnIndex]; //column blocks
         velocity_block_indices_t firstBlockIndices;
         velocity_block_indices_t lastBlockIndices;
         vmesh->getIndices(cblocks[0],
                          firstBlockIndices[0], firstBlockIndices[1], firstBlockIndices[2]);
         vmesh->getIndices(cblocks[n_cblocks - 1],
                          lastBlockIndices[0], lastBlockIndices[1], lastBlockIndices[2]);
         swapBlockIndices(firstBlockIndices, dimension);
         swapBlockIndices(lastBlockIndices, dimension);

         const Real firstBlock_dv {vmesh->getCellDx(cblocks[0], dimension)};
         const Real lastBlock_dv {vmesh->getCellDx(cblocks[n_cblocks - 1], dimension)};

         /*firstBlockV is in z the minimum velocity value of the lower
          * edge in source grid.
           *lastBlockV is in z the maximum velocity value of the upper
          * edge in source grid. Added 1.01*dv to account for unexpected issues*/
         
         auto firstBlockCoords {vmesh->getBlockCoordinates(cblocks[0])};
         auto lastBlockCoords {vmesh->getBlockCoordinates(cblocks[n_cblocks - 1])};

         Realf firstBlockMinV {firstBlockCoords[dimension]};
         Realf lastBlockMaxV {lastBlockCoords[dimension] + WID * lastBlock_dv};
         //Realf lastBlockMaxV = (WID * (lastBlockIndices[2] + 1)) * dv + v_min;

         /*gk is now the k value in terms of cells in target
         grid. This distance between max_intersectionMin (so lagrangian
         plan, well max value here) and V of source grid, divided by
         intersection_dk to find out how many grid cells that is*/

         calculate_intersections(spatial_cell, cblocks[0], popID, map_order, dimension, intersection, intersection_di, intersection_dj, intersection_dk, 0);
         // std::cerr << "v_min: " << v_min << ", firstBlockMinV: " << firstBlockMinV << ", min_intersectionMin:" << min_intersectionMin << ", max_intersectionMin: " << max_intersectionMin << "\n"; 
         //const int firstBlock_gk = (int)((firstBlockMinV - max_intersectionMin)/intersection_dk);
         // Assumed here: intersection thingie is linear operator so index depends on just difference in eulerian k-index and ratio of eulerian dv and lagrangian dk
         //const int lastBlock_gk = firstBlock_gk + (int)(lastBlockIndices[2] - firstBlockIndices[2] + 1) * WID * (firstBlock_dv / intersection_dk);
         //const int lastBlock_gk = (int)((lastBlockMaxV - min_intersectionMin)/intersection_dk);

         // std::cerr << "firstBlock_gk: " << firstBlock_gk << ", old lastBlock_gk: " << (int)((lastBlockMaxV - min_intersectionMin)/intersection_dk) << ", new lastBlock_gk: " << lastBlock_gk << "\n";

         //int firstBlockIndexK = firstBlock_gk/WID;
         //int lastBlockIndexK = lastBlock_gk/WID;

         int firstBlockIndexK {to_indexK(firstBlockMinV, max_intersectionMin, intersection_dk / firstBlock_dv, dimension, popID)};
         int lastBlockIndexK {to_indexK(lastBlockMaxV, min_intersectionMin, intersection_dk / firstBlock_dv, dimension, popID)};

         // std::cerr << "Old firstBlockIndexK: " << (int)((firstBlockMinV - max_intersectionMin)/intersection_dk) / WID << ", new firstBlockIndexK: " << firstBlockIndexK << ", old lastBlockIndexK: " << (int)((lastBlockMaxV - min_intersectionMin)/intersection_dk) / WID << ", new lastBlockIndexK" << lastBlockIndexK << "\n"; 

         int wallmargin = Parameters::bailout_velocity_space_wall_margin;
         //now enforce mesh limits for target column blocks
         firstBlockIndexK = (firstBlockIndexK >= 0)            ? firstBlockIndexK : 0;
         firstBlockIndexK = (firstBlockIndexK < max_v_length ) ? firstBlockIndexK : max_v_length - 1;
         lastBlockIndexK  = (lastBlockIndexK  >= 0)            ? lastBlockIndexK  : 0;
         lastBlockIndexK  = (lastBlockIndexK  < max_v_length ) ? lastBlockIndexK  : max_v_length - 1;
         if(firstBlockIndexK < wallmargin
            || firstBlockIndexK >= max_v_length - wallmargin
            || lastBlockIndexK < wallmargin
            || lastBlockIndexK >= max_v_length - wallmargin
         ) {
            string message = "Some target blocks in acceleration are going to be less than ";
            message += std::to_string(wallmargin);
            message += " blocks away from the current velocity space walls for population ";
            message += getObjectWrapper().particleSpecies[popID].name;
            message += " at CellID ";
            message += std::to_string(static_cast<int>(spatial_cell->parameters[CellParams::CELLID]));
            message += ". Consider expanding velocity space for that population.";
            bailout(true, message, __FILE__, __LINE__);
         }

         //store source blocks
         for (uint blockK = firstBlockIndices[2]; blockK <= lastBlockIndices[2]; blockK++){
            isSourceBlock[blockK] = true;
         }

         //store target blocks
         for (uint blockK = firstBlockIndexK; (int)blockK <= lastBlockIndexK; blockK++){
            isTargetBlock[blockK]=true;
         }

         //store also for each column firstBlockIndexK, and lastBlockIndexK
         columnMinBlockK.push_back(firstBlockIndexK);
         columnMaxBlockK.push_back(lastBlockIndexK);
      }

      //now add target blocks that do not yet exist and remove source blocks
      //that are not target blocks
      for (uint blockK = 0; blockK < MAX_BLOCKS_PER_DIM; blockK++){
         if(isTargetBlock[blockK] && !isSourceBlock[blockK] )  {
            const int targetBlock =
               setFirstBlockIndices[0] * block_indices_to_id[0] +
               setFirstBlockIndices[1] * block_indices_to_id[1] +
               blockK                  * block_indices_to_id[2];
            addVelocityBlock(targetBlock, vmesh, blockContainer);

         }
         if(!isTargetBlock[blockK] && isSourceBlock[blockK] )  {
            const int targetBlock =
               setFirstBlockIndices[0] * block_indices_to_id[0] +
               setFirstBlockIndices[1] * block_indices_to_id[1] +
               blockK                  * block_indices_to_id[2];

            spatial_cell->remove_velocity_block(targetBlock, popID);
         }
      }

     /*now store pointer to blocks, cannot do it at the same time as adding
      them since they might move due to re-allocations or migrated when
      removing blocks*/
      for (int blockK = 0; blockK < MAX_BLOCKS_PER_DIM; blockK++){
         if(isTargetBlock[blockK])  {
            const int targetBlock =
               setFirstBlockIndices[0] * block_indices_to_id[0] +
               setFirstBlockIndices[1] * block_indices_to_id[1] +
               blockK                  * block_indices_to_id[2];
            const vmesh::LocalID tblockLID = vmesh->getLocalID(targetBlock);
            // Get pointer to target block data.
            blockIndexToBlockData[blockK] = blockContainer->getData(tblockLID);
         }
      }



      // loop over columns in set and do the mapping
      valuesColumnOffset = 0; //offset to values array for data in a column in this set
      for(uint columnIndex = setColumnOffsets[setIndex]; columnIndex < setColumnOffsets[setIndex] + setNumColumns[setIndex] ; columnIndex ++){
         //phiprof::Timer columnTimer {"mapping_over_columns"};
         const vmesh::LocalID n_cblocks = columnNumBlocks[columnIndex];
         vmesh::GlobalID* cblocks = blocks + columnBlockOffsets[columnIndex]; //column blocks

         // compute the common indices for this block column set
         //First block in column
         velocity_block_indices_t block_indices_begin;
         vmesh->getIndices(cblocks[0],block_indices_begin[0],block_indices_begin[1],block_indices_begin[2]);

         // Switch block indices according to dimensions, the algorithm has
         // been written for integrating along z.
         swapBlockIndices(block_indices_begin, dimension);

         // TODO is this stupid?
         std::vector<Realf> dvs ((n_cblocks + 2) * WID);
         for (int i = 0; i < n_cblocks; ++i) {
            const Real dv {vmesh->getCellDx(cblocks[i], dimension)};
            for (int j = 0; j < WID; ++j) {
               dvs[(i + 1)*WID + j] = dv;
            }
         }

         // Hideous
         auto indicesFirst {vmesh->getIndices(cblocks[0])};
         auto indicesLast {vmesh->getIndices(cblocks[n_cblocks - 1])};
         const Real dvFirst {vmesh::getMeshWrapper()->at(popID).getBlockDxFromIndex(indicesFirst[dimension] - 1, dimension) / WID};
         const Real dvLast {vmesh::getMeshWrapper()->at(popID).getBlockDxFromIndex(indicesLast[dimension] + 1, dimension) / WID};
         for (int j = 0; j < WID; ++j) {
            dvs[j] = dvFirst;
            dvs[(n_cblocks + 1) * WID + j] = dvLast;
         }

         //std::cerr << "dvs\n";
         //for (auto i : dvs) {
         //   std::cerr << i << "\n";
         //}

         /*  i,j,k are now relative to the order in which we copied data to the values array.
             After this point in the k,j,i loops there should be no branches based on dimensions

             Note that the i dimension is vectorized, and thus there are no loops over i
         */
         for (int j = 0; j < WID; j += VECL/WID){
            //phiprof::Timer jTimer {"j_loop"};
            // create vectors with the i and j indices in the vector position on the plane.
            #if VECL == 4 && WID == 4
            const Veci i_indices = Veci({0, 1, 2, 3});
            const Veci j_indices = Veci({j, j, j, j});
            #elif VECL == 4 && WID == 8
            cerr << __FILE__ << ":" << __LINE__ << ": VECL == 4 && WID == 8 cannot work!" << endl;
            abort();
            #elif VECL == 8 && WID == 4
            const Veci i_indices = Veci({0, 1, 2, 3,
                     0, 1, 2, 3});
            const Veci j_indices = Veci({j, j, j, j,
                     j + 1, j + 1, j + 1, j + 1});
            #elif VECL == 8 && WID == 8
            const Veci i_indices = Veci({0, 1, 2, 3, 4, 5, 6, 7});
            const Veci j_indices = Veci({j, j, j, j, j, j, j, j});
            #elif VECL == 16 && WID == 4
            const Veci i_indices = Veci({0, 1, 2, 3,
                     0, 1, 2, 3,
                     0, 1, 2, 3,
                     0, 1, 2, 3});
            const Veci j_indices = Veci({j, j, j, j,
                     j + 1, j + 1, j + 1, j + 1,
                     j + 2, j + 2, j + 2, j + 2,
                     j + 3, j + 3, j + 3, j + 3});
            #elif VECL == 16 && WID == 8
            const Veci i_indices = Veci({0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7});
            const Veci j_indices = Veci({j,   j,   j,   j,   j,   j,   j,   j,
                     j+1, j+1, j+1, j+1, j+1, j+1, j+1, j+1});
            #elif VECL == 16 && WID == 16
            const Veci i_indices = Veci({0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15});
            const Veci j_indices = Veci({j, j, j, j, j, j, j, j, j, j,  j,  j,  j,  j,  j, j});
            #elif VECL == 32 && WID == 4
            cerr << __FILE__ << ":" << __LINE__ << ": VECL == 32 && WID == 4 cannot work, too long vector for one plane!" << endl;
            abort();
            #elif VECL == 32 && WID == 8
            const Veci i_indices = Veci({0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7});
            const Veci j_indices = Veci({j,   j,   j,   j,   j,   j,   j,   j,
                     j+1, j+1, j+1, j+1, j+1, j+1, j+1, j+1,
                     j+2, j+2, j+2, j+2, j+2, j+2, j+2, j+2,
                     j+3, j+3, j+3, j+3, j+3, j+3, j+3, j+3});
            #elif VECL == 64 && WID == 4
            cerr << __FILE__ << ":" << __LINE__ << ": VECL == 64 && WID == 4 cannot work, too long vector for one plane!" << endl;
            abort();
            #elif VECL == 64 && WID == 8
            const Veci i_indices = Veci({0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7,
                     0, 1, 2, 3, 4, 5, 6, 7});
            const Veci j_indices = Veci({j,   j,   j,   j,   j,   j,   j,   j,
                     j+1, j+1, j+1, j+1, j+1, j+1, j+1, j+1,
                     j+2, j+2, j+2, j+2, j+2, j+2, j+2, j+2,
                     j+3, j+3, j+3, j+3, j+3, j+3, j+3, j+3,
                     j+4, j+4, j+4, j+4, j+4, j+4, j+4, j+4,
                     j+5, j+5, j+5, j+5, j+5, j+5, j+5, j+5,
                     j+6, j+6, j+6, j+6, j+6, j+6, j+6, j+6,
                     j+7, j+7, j+7, j+7, j+7, j+7, j+7, j+7});
            #else
            cerr << __FILE__ << ":" << __LINE__ << ": Missing implementation for VECL=" << VECL << " and WID=" << WID << "!" << endl;
            abort();
            #endif

            const Veci  target_cell_index_common =
               i_indices * cell_indices_to_id[0] +
               j_indices * cell_indices_to_id[1];
       
            /* 
               intersection_min is the intersection z coordinate (z after
               swaps that is) of the lowest possible z plane for each i,j
               index (i in vector)
            */

            // TODO potential error here: We use dk from first block for every block
            calculate_intersections(spatial_cell, cblocks[0], popID, map_order, dimension, intersection, intersection_di, intersection_dj, intersection_dk, 0);

            auto firstBlockCoords {vmesh->getBlockCoordinates(cblocks[0])};
            auto firstBlockDv {vmesh->getCellSize(cblocks[0])};
            auto firstBlockIndex {vmesh->getIndices(cblocks[0])[dimension]};
            swapIndices(firstBlockCoords, dimension);
            swapIndices(firstBlockDv, dimension);

            Realf intersection_di_global {(firstBlockCoords[0] - vMin[0]) * intersection_di / firstBlockDv[0]};
            Realf intersection_dj_global {(firstBlockCoords[1] - vMin[1]) * intersection_dj / firstBlockDv[1]};

            // TODO We assume di/dj is constant in the vector. Looks like we only operate inside blocks, so I think that's true
            // Code is broken even when only accelerating in dy. So it's not this that's the biggest issue
            const Vec intersection_min = intersection + intersection_di_global + intersection_dj_global + to_realf(i_indices) * intersection_di + to_realf(j_indices) * intersection_dj;

            Real dv {firstBlockDv[2]};
            Real i_dv {1.0/dv};

            /*compute some initial values, that are used to set up the
             * shifting of values as we go through all blocks in
             * order. See comments where they are shifted for
             * explanations of their meaning*/

/*
            Vec lagrangian_v_r((v_r-intersection_min)/intersection_dk);
#if VECTORCLASS_H >= 20000
            Veci lagrangian_gk_r=truncatei(lagrangian_v_r);
#else
            Veci lagrangian_gk_r=truncate_to_int(lagrangian_v_r);
#endif
*/
            const double gk_ratio {intersection_dk * i_dv};
            // std::cerr << "gk_ratio is " << gk_ratio << "\n";
            Vec v_r(firstBlockCoords[2]);
            Veci lagrangian_gk_r = to_gk(v_r, intersection_min, gk_ratio, dimension, popID);
            Vec k_r(firstBlockIndex * WID);   // TODO wtf is this actually?

            // std::cerr << "First old gk_r: " << truncatei((v_r-intersection_min)/intersection_dk)[0] << ", new gk_r: " << lagrangian_gk_r[0] << "\n";
            // std::cerr << "firstBlockIndex: " << firstBlockIndex << ", v_r: " << v_r[0] << ", k_r: " << k_r[0] << "\n";

            /*compute location of min and max, this does not change for one
             * column (or even for this set of intersections, and can be used
             * to quickly compute max and min later on*/
            //TODO, these can be computed much earlier, since they are
            //identiacal for each set of intersections
            Vec lagrangian_v_r = to_lagrangian(v_r, intersection_min);
            int minGkIndex=0, maxGkIndex=0; // 0 for compiler
            {
               Real maxV = std::numeric_limits<Real>::min();
               Real minV = std::numeric_limits<Real>::max();
               for(int i = 0; i < VECL; i++) {
                  if ( lagrangian_v_r[i] > maxV) {
                     maxV = lagrangian_v_r[i];
                     maxGkIndex = i;
                  }
                  if ( lagrangian_v_r[i] < minV) {
                     minV = lagrangian_v_r[i];
                     minGkIndex = i;
                  }
               }
            }

            // Precalculate values for innermost loop
            //phiprof::Timer precalcLoop {"precalc_loop"};
            int gkMinGlobal {columnMinBlockK[columnIndex] * WID};
            int gkMaxGlobal {(columnMaxBlockK[columnIndex] + 1) * WID - 1};
            std::vector<Vec> euler_gks (gkMaxGlobal - gkMinGlobal + 1);
            for (size_t i = 0; i < euler_gks.size(); ++i) {
               int gk = i + gkMinGlobal;
               Vec lagrangian_coord = gk_to_lagrangian(gk + 1, intersection_min, gk_ratio, dimension, popID);
               euler_gks[i] = lagrangian_to_euler(lagrangian_coord, dimension, popID);
            }
            //precalcLoop.stop();

            // loop through all blocks in column and compute the mapping as integrals.
            for (uint k=0; k < WID * n_cblocks; ++k ){
               //phiprof::Timer kTimer {"k_loop"};
               // Compute reconstructions
               // values + i_pcolumnv(n_cblocks, -1, j, 0) is the starting point of the column data for fixed j
               // k + WID is the index where we have stored k index, WID amount of padding.
               #ifdef ACC_SEMILAG_PLM
               Vec a[2];
               compute_plm_coeff(values + valuesColumnOffset + i_pcolumnv(j, 0, -1, n_cblocks), k + WID , a, spatial_cell->getVelocityBlockMinValue(popID));
               #endif
               #ifdef ACC_SEMILAG_PPM
               Vec a[3];
               //compute_ppm_coeff(values + valuesColumnOffset + i_pcolumnv(j, 0, -1, n_cblocks), h4, k + WID, a, spatial_cell->getVelocityBlockMinValue(popID));
               compute_ppm_coeff_nonuniform(dvs.data(), values + valuesColumnOffset + i_pcolumnv(j, 0, -1, n_cblocks), h4, k + WID, a, spatial_cell->getVelocityBlockMinValue(popID));
               #endif
               #ifdef ACC_SEMILAG_PQM
               Vec a[5];
               compute_pqm_coeff(values + valuesColumnOffset + i_pcolumnv(j, 0, -1, n_cblocks), h8, k + WID, a, spatial_cell->getVelocityBlockMinValue(popID));
               #endif

               // I think...
               if (k % WID == 0) {
                  // This one can probably be refactored away
                  // calculate_intersections(spatial_cell, cblocks[k/WID], popID, map_order, dimension, intersection, intersection_di, intersection_dj, intersection_dk, 0);
                  // std::cerr << "Dim " << dimension << ", k " << k << ", intersection_dk " << intersection_dk << "\n";
               }

               // set the initial value for the integrand at the boundary at v = 0
               // (in reduced cell units), this will be shifted to target_density_1, see below.
               Vec target_density_r(0.0);

               // v_l, v_r are the left and right velocity coordinates of source cell. Left is the old right.
               Vec v_l = v_r;
               v_r += vmesh->getCellDx(cblocks[k/WID], dimension);
            
               Vec k_l = k_r;
               k_r += 1;

               // TODO WRONG!!!
               // left(l) and right(r) k values (global index) in the target
               // Lagrangian grid, the intersecting cells. Again old right is new left.
               const Veci lagrangian_gk_l = lagrangian_gk_r;
//#if VECTORCLASS_H >= 20000
//               lagrangian_gk_r = truncatei((v_r-intersection_min) / intersection_dk);
//#else
//               lagrangian_gk_r = truncate_to_int((v_r-intersection_min) / intersection_dk);
//#endif
               // TODO does this actually make sense?
               //lagrangian_gk_r = lagrangian_gk_r_first + k * gk_ratio + 1;
               lagrangian_gk_r = to_gk(v_r, intersection_min, gk_ratio, dimension, popID);
               // std::cerr << "old gk_r: " << truncatei((v_r-intersection_min) / intersection_dk)[0] << ", new gk_r: " << lagrangian_gk_r[0] << "\n";

               //limits in lagrangian k for target column. Also take into
               //account limits of target column
               // TODO is this correct?
               int minGk = std::max(int(lagrangian_gk_l[minGkIndex]), int(columnMinBlockK[columnIndex] * WID));
               int maxGk = std::min(int(lagrangian_gk_r[maxGkIndex]), int((columnMaxBlockK[columnIndex] + 1) * WID - 1));
               // std::cerr << "minGkIndex: " << minGkIndex << " = " << lagrangian_gk_l[minGkIndex] << ", columnMinBlockK: " << columnMinBlockK[columnIndex] << " = " << columnMinBlockK[columnIndex] * WID << "\n";
               // std::cerr << "maxGkIndex: " << maxGkIndex << " = " << lagrangian_gk_r[maxGkIndex] << ", columnMaxBlockK: " << columnMaxBlockK[columnIndex] << " = " << (columnMaxBlockK[columnIndex] + 1) * WID - 1 << "\n";
               // std::cerr << "minGk: " << minGk << ", maxGk: " << maxGk << "\n";

               for(int gk = minGk; gk <= maxGk; gk++){
                  //phiprof::Timer gkTimer {"gk_loop"};
                  const int blockK = gk/WID;
                  const int gk_mod_WID = (gk - blockK * WID);

                  
                  //cell indices in the target block  (TODO: to be replaced by
                  //compile time generated scatter write operation)
                  const Veci target_cell(target_cell_index_common + gk_mod_WID * cell_indices_to_id[2]);

                  //the velocity between which we will integrate to put mass
                  //in the target cell. If both v_r and v_l are in same cell
                  //then v_1,v_2 should be between v_l and v_r.
                  //v_1 and v_2 normalized to be between 0 and 1 in the cell.
                  //For vector elements where gk is already larger than needed (lagrangian_gk_r), v_2=v_1=v_r and thus the value is zero.
                  //const Vec v_norm_r = (  min(  max( (gk + 1) * intersection_dk + intersection_min, v_l), v_r) - v_l) * i_dv;


                  // std::cerr << "old v_norm_r: " << (gk + 1) * intersection_dk << ", new v_norm_r: " << (euler_v - vMin[2]) * intersection_dk / dv << "\n";

                  Real targetDx {vmesh::getMeshWrapper()->at(popID).getCellDxFromIndex(gk, dimension)};
                  //std::cerr << "targetDx is " << targetDx << "\n";

                  // TODO there's still something wrong in here...
                  // Vec lagrangian_coord = gk_to_lagrangian(gk + 1, intersection_min, gk_ratio, dimension, popID);
                  // const Vec euler_gk = lagrangian_to_euler(lagrangian_coord, dimension, popID);

                  // Which one is it??
                  //Vec sourceDx = get_source_dx(euler_gk, dimension, popID);
                  Real sourceDx = dvs[k + WID];

                  const Vec v_norm_r = (min(max(euler_gks[gk - gkMinGlobal], k_l), k_r) - k_l);
                  // std::cerr << std::fixed << std::setprecision(6);
                  // std::cerr << "intersection_min: " << intersection_min[0] << ", intersection_dk: " << intersection_dk << "\n";
                  // std::cerr << "Old lagrangian_coord: " << ((gk + 1) * intersection_dk + intersection_min)[0] << ", new lagrangian_coord: " << lagrangian_coord[0] << "\n";
                  // std::cerr << "old k_l: " << (v_l * i_dv)[0] << ", new k_l" << k_l[0] << ", old k_r: " << (v_r * i_dv)[0] << ", new k_r" << k_r[0] << ", old euler_gk:" << (((gk + 1) * intersection_dk + intersection_min) * i_dv)[0] << ", new euler_gk: " << euler_gk[0] << "\n";
                  // std::cerr << "old v_norm_r: " << ((  min(  max( (gk + 1) * intersection_dk + intersection_min, v_l), v_r) - v_l) * i_dv)[0] << ", new: " << v_norm_r[0] << "\n";

                  // I think???
                  //const Vec euler_gk {to_double(gk - lagrangian_gk_r_first) * (dv / intersection_dk) + intersection_min * i_dv};
                  // const Vec euler_gk {(gk + 1) * gk_ratio + intersection_min * i_dv}; // idk what's up with this so don't ask
                  // const Vec v_norm_r = min(  max( euler_gk, k_l), k_r) - k_l;

                  /*shift, old right is new left*/
                  const Vec target_density_l = target_density_r;

                  // compute right integrand
                  #ifdef ACC_SEMILAG_PLM
                  target_density_r =
                     v_norm_r * ( a[0] + v_norm_r * a[1] );
                  #endif
                  #ifdef ACC_SEMILAG_PPM
                  target_density_r =
                     v_norm_r * ( a[0] + v_norm_r * ( a[1] + v_norm_r * a[2] ) );

                  #endif
                  #ifdef ACC_SEMILAG_PQM
                  target_density_r =
                     v_norm_r * ( a[0] + v_norm_r * ( a[1] + v_norm_r * ( a[2] + v_norm_r * ( a[3] + v_norm_r * a[4] ) ) ) );
                  #endif

                  //store values, one element at a time. All blocks
                  //have been created by now.
                  //TODO replace by vector version & scatter & gather operation


                  if(dimension == 2) {
                     Realf* targetDataPointer = blockIndexToBlockData[blockK] + j * cell_indices_to_id[1] + gk_mod_WID * cell_indices_to_id[2];
                     Vec targetData;
                     targetData.load_a(targetDataPointer);
                     targetData += (sourceDx / targetDx) * (target_density_r - target_density_l);
                     //targetData += (target_density_r - target_density_l);
                     targetData.store_a(targetDataPointer);
                  }
                  else{
                     // total value of integrand
                     const Vec target_density = target_density_r - target_density_l;
                     #pragma omp simd
                     for (int target_i=0; target_i < VECL; ++target_i) {
                        const Realf tval = target_density[target_i];
                        const uint tcell = target_cell[target_i];
                        blockIndexToBlockData[blockK][tcell] += (sourceDx / targetDx) * tval;
                        //blockIndexToBlockData[blockK][tcell] += tval;
                     }  // for-loop over vector elements
                  }

               } // for loop over target k-indices of current source block
            } // for-loop over source blocks
         } //for loop over j index
         valuesColumnOffset += (n_cblocks + 2) * (WID3/VECL) ;// there are WID3/VECL elements of type Vec per block
      } //for loop over columns

   }
   delete [] blocks;
   return true;
}
