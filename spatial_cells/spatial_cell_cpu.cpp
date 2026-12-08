/*
 * This file is part of Vlasiator.
 * Copyright 2010-2024 Finnish Meteorological Institute and University of Helsinki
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

#include "spatial_cell_cpu.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_set>

#include "spatial_cell_wrapper.hpp"
#include "../object_wrapper.h"

#ifdef DEBUG_VLASIATOR
#ifndef DEBUG_SPATIAL_CELL
   #define DEBUG_SPATIAL_CELL
#endif
#endif

using namespace std;

namespace spatial_cell {
   int SpatialCell::activePopID = 0;
   int SpatialCell::activeTimeclass = -1;
   std::vector<std::pair<uint, int>> SpatialCell::activePopIndices = {};

   uint64_t SpatialCell::mpi_transfer_type = 0;
   bool SpatialCell::mpiTransferAtSysBoundaries = false;

   SpatialCell::SpatialCell() {
      // Block list and cache always have room for all blocks
      this->sysBoundaryLayer=0; // Default value, layer not yet initialized
      for (unsigned int i=0; i<WID3; ++i) {
         null_block_data[i] = 0.0;
      }

      // reset spatial cell parameters
      for (unsigned int i = 0; i < CellParams::N_SPATIAL_CELL_PARAMS; i++) {
         this->parameters[i]=0.0;
      }

      // initialize true moment vectors to 0
      this->trueRhom.resize(P::tcInterpolationPoints);
      this->trueRhoq.resize(P::tcInterpolationPoints);
      this->trueV.resize(P::tcInterpolationPoints);
      this->trueP.resize(P::tcInterpolationPoints);
      this->timestamps.resize(P::tcInterpolationPoints);

      for (uint i = 0; i < (uint)P::tcInterpolationPoints; i++) {
         this->trueRhom[i] = 0.0;
         this->trueRhoq[i] = 0.0;
         this->trueV[i] = {0.0, 0.0, 0.0};
         this->trueP[i] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
         this->timestamps[i] = 0.0;
      }

      // reset BVOL derivatives
      for (unsigned int i = 0; i < bvolderivatives::N_BVOL_DERIVATIVES; i++) {
         this->derivativesBVOL[i]=0;
      }

      for (unsigned int i = 0; i < MAX_NEIGHBORS_PER_DIM; ++i) {
         this->neighbor_number_of_blocks[i] = 0;
         this->neighbor_block_data[i] = NULL;
      }

      //is transferred by default
      this->mpiTransferEnabled=true;

      // Set correct number of populations
      populations.resize(getObjectWrapper().particleSpecies.size());

      // Set velocity meshes
      for (uint popID=0; popID<populations.size(); ++popID) {
         const species::Species& spec = getObjectWrapper().particleSpecies[popID];
         get_velocity_mesh(popID)->initialize(spec.velocityMesh);
         populations[popID].velocityBlockMinValue = spec.sparseMinValue;
         populations[popID].N_blocks = 0;

         for (int tc = 0; tc <= P::initialMaxTimeclass; tc++){
            // ghostPopulations[{popID,tc}] = std::copy<Population>(Population{populations[popID]});
            ghostPopulations.try_emplace({popID,tc}, populations[popID]);
         }
      }

      // new pointers for vectors
      velocity_block_with_content_list = new std::vector<vmesh::GlobalID>(1);
      velocity_block_with_no_content_list = new std::vector<vmesh::GlobalID>(1);
      velocity_block_with_content_list->clear();
      velocity_block_with_no_content_list->clear();
   }

   SpatialCell::~SpatialCell() {
      delete velocity_block_with_content_list;
      delete velocity_block_with_no_content_list;
   }

   SpatialCell::SpatialCell(const SpatialCell& other) {
      // These should be empty when created, but let's play safe.
      velocity_block_with_content_list = new std::vector<vmesh::GlobalID>(*(other.velocity_block_with_content_list));
      velocity_block_with_no_content_list = new std::vector<vmesh::GlobalID>(*(other.velocity_block_with_no_content_list));

      // Member variables
      ioLocalCellId = other.ioLocalCellId;
      sysBoundaryFlag = other.sysBoundaryFlag;
      sysBoundaryLayer = other.sysBoundaryLayer;
      sysBoundaryLayerNew = other.sysBoundaryLayerNew;
      velocity_block_with_content_list_size = other.velocity_block_with_content_list_size;
      mpiTransferEnabled = other.mpiTransferEnabled;
      for (unsigned int i=0; i<bvolderivatives::N_BVOL_DERIVATIVES; ++i) {
         derivativesBVOL[i] = other.derivativesBVOL[i];
      }
      for (unsigned int i=0; i<CellParams::N_SPATIAL_CELL_PARAMS; ++i) {
         parameters[i] = other.parameters[i];
      }
      // initialize true moment vectors to 0
      this->trueRhom.resize(P::tcInterpolationPoints);
      this->trueRhoq.resize(P::tcInterpolationPoints);
      this->trueV.resize(P::tcInterpolationPoints);
      this->trueP.resize(P::tcInterpolationPoints);
      this->timestamps.resize(P::tcInterpolationPoints);
      for (unsigned int i=0; i<(uint)P::tcInterpolationPoints; ++i) {
         trueRhom[i] = other.trueRhom[i];
         trueRhoq[i] = other.trueRhoq[i];
         trueV[i] = other.trueV[i];
         trueP[i] = other.trueP[i];
         timestamps[i] = other.timestamps[i];
      }
      for (unsigned int i=0; i<WID3; ++i) {
         null_block_data[i] = 0.0;
      }
      for (unsigned int i=0; i<MAX_NEIGHBORS_PER_DIM; ++i) {
         neighbor_block_data[i] = other.neighbor_block_data[i];
         neighbor_number_of_blocks[i] = other.neighbor_number_of_blocks[i];
      }

      if (other.face_neighbor_ranks.size()>0) {
         face_neighbor_ranks = std::map<int,std::set<int>>(other.face_neighbor_ranks);
      }
      if (other.populations.size()>0) {
         populations = std::vector<spatial_cell::Population>(other.populations);
	 ghostPopulations = std::map<std::pair<const uint, const int>, spatial_cell::Population>(other.ghostPopulations);
      }
   }
   const SpatialCell& SpatialCell::operator=(const SpatialCell& other) {
      // Used for refining spatial cells
      delete velocity_block_with_content_list;
      delete velocity_block_with_no_content_list;

      // These should be empty when created, but let's play safe.
      velocity_block_with_content_list = new std::vector<vmesh::GlobalID>(*(other.velocity_block_with_content_list));
      velocity_block_with_no_content_list = new std::vector<vmesh::GlobalID>(*(other.velocity_block_with_no_content_list));
      // Member variables
      ioLocalCellId = other.ioLocalCellId;
      sysBoundaryFlag = other.sysBoundaryFlag;
      sysBoundaryLayer = other.sysBoundaryLayer;
      sysBoundaryLayerNew = other.sysBoundaryLayerNew;
      velocity_block_with_content_list_size = other.velocity_block_with_content_list_size;
      mpiTransferEnabled = other.mpiTransferEnabled;
      for (unsigned int i=0; i<bvolderivatives::N_BVOL_DERIVATIVES; ++i) {
         derivativesBVOL[i] = other.derivativesBVOL[i];
      }
      for (unsigned int i=0; i<CellParams::N_SPATIAL_CELL_PARAMS; ++i) {
         parameters[i] = other.parameters[i];
      }
      // initialize true moment vectors to 0
      this->trueRhom.resize(P::tcInterpolationPoints);
      this->trueRhoq.resize(P::tcInterpolationPoints);
      this->trueV.resize(P::tcInterpolationPoints);
      this->trueP.resize(P::tcInterpolationPoints);
      this->timestamps.resize(P::tcInterpolationPoints);
      for (unsigned int i=0; i<(uint)P::tcInterpolationPoints; ++i) {
         trueRhom[i] = other.trueRhom[i];
         trueRhoq[i] = other.trueRhoq[i];
         trueV[i] = other.trueV[i];
         trueP[i] = other.trueP[i];
         timestamps[i] = other.timestamps[i];
      }
      for (unsigned int i=0; i<WID3; ++i) {
         null_block_data[i] = 0.0;
      }
      for (unsigned int i=0; i<MAX_NEIGHBORS_PER_DIM; ++i) {
         neighbor_block_data[i] = other.neighbor_block_data[i];
         neighbor_number_of_blocks[i] = other.neighbor_number_of_blocks[i];
      }

      face_neighbor_ranks.clear(); // Needs re-building after refinement
      populations = std::vector<spatial_cell::Population>(other.populations);
      ghostPopulations = std::map<std::pair<const uint, const int>, spatial_cell::Population>(other.ghostPopulations);

      return *this;
   }

   /** Adds "important" and removes "unimportant" velocity blocks
    * to/from this cell.
    *
    * velocity_block_with_content_list needs to be up to date in local and remote cells.
    * velocity_block_with_no_content_list needs to be up to date in local cells.
    *
    * update_velocity_block_with_content_lists() should have
    * been called with the current distribution function values, and then the content list transferred.
    *
    * Removes all velocity blocks from this spatial cell which don't
    * have content and don't have spatial or velocity neighbors with
    * content.  Adds neighbors for all velocity blocks which do have
    * content (including spatial neighbors).  All cells in
    * spatial_neighbors are assumed to be neighbors of this cell.
    *
    * This function is thread-safe when called for different cells
    * per thread. We need the block_has_content vector from
    * neighbouring cells, but these are not written to here. We only
    * modify local cell.
    **/
   void SpatialCell::adjust_velocity_blocks(const std::vector<SpatialCell*>& spatial_neighbors,
                                            const uint popID,bool doDeleteEmptyBlocks, const int timeclass) {
      debug_ghostpopulation_check(popID, timeclass);

      //  This set contains all those cellids which have neighbors in any
      //  of the 6-dimensions Actually, we would only need to add
      //  local blocks with no content here, as blocks with content
      //  do not need to be created and also will not be removed as
      //  we only check for removal for blocks with no content
      std::unordered_set<vmesh::GlobalID> neighbors_have_content;

      Population& pop = get_population(popID, timeclass);

      //add neighbor content info for velocity space neighbors to map. We loop over blocks
      //with content and raise the neighbors_have_content for
      //itself, and for all its neighbors
      const size_t local_content_list_size = pop.velocity_block_with_content_list->size();
      for (vmesh::LocalID block_index=0; block_index<local_content_list_size; ++block_index) {
         vmesh::GlobalID block = pop.velocity_block_with_content_list->at(block_index);

         const velocity_block_indices_t indices = SpatialCell::get_velocity_block_indices(popID,block,timeclass);
         neighbors_have_content.insert(block); //also add the cell itself

         int addWidthV = getObjectWrapper().particleSpecies[popID].sparseBlockAddWidthV;
         for (int offset_vx=-addWidthV;offset_vx<=addWidthV;offset_vx++) {
            for (int offset_vy=-addWidthV;offset_vy<=addWidthV;offset_vy++) {
               for (int offset_vz=-addWidthV;offset_vz<=addWidthV;offset_vz++) {
                  const vmesh::GlobalID neighbor_block
                     = get_velocity_block(popID,{{indices[0]+offset_vx,indices[1]+offset_vy,indices[2]+offset_vz}},timeclass);
                  neighbors_have_content.insert(neighbor_block); //add all potential ngbrs of this block with content
               }
            }
         }
      }

      //add neighbor content info for spatial space neighbors to map. We loop over
      //neighbor cell lists with existing blocks, and raise the
      //flag for the local block with same block id
      for (std::vector<SpatialCell*>::const_iterator neighbor = spatial_neighbors.begin();
           neighbor != spatial_neighbors.end(); ++neighbor) {
         Population& npop = (*neighbor)->get_population(popID,timeclass);
         size_t n_neigh_blocks = npop.velocity_block_with_content_list->size();
         for (vmesh::LocalID block_index=0; block_index < n_neigh_blocks; ++block_index) {
            vmesh::GlobalID block = npop.velocity_block_with_content_list->at(block_index);
            neighbors_have_content.insert(block);
         }
      }


      /*  this is handled at top level now! Also makes this loop obsolete
      to make this work with timeclasses, we must add the following loops:

      1. adding velocity blocks to places where matter might flow to from neighbours,
      taking into consideration the neighbours' every timeclass mesh

      2. Make this such that we don't unnecessarily do cross-timeclass neighbours

      */
      
      // timeclass addition loop:
      /*
      for (std::vector<SpatialCell*>::const_iterator neighbor=spatial_neighbors.begin();
           neighbor != spatial_neighbors.end(); ++neighbor) { // go through neighbors
         for (int tc : (*neighbor)->requested_timeclass_ghosts) { // go through neighbors' vmesh tc:s

            auto* ghostPopVmesh = (*neighbor)->get_velocity_mesh_ghost(popID, tc); // get the ghost population
            for (vmesh::LocalID block_index = 0; block_index<ghostPopVmesh->size(); ++block_index) { //go through the vmesh of the ghost population
               const vmesh::GlobalID globalID = ghostPopVmesh->getGlobalID(block_index);
               std::cout << __FILE__<<":"<<__LINE__<< "globalID " << globalID <<"\n"; 

               if (compute_block_has_content(globalID, popID, tc)) {
                  neighbors_have_content.insert(globalID);
               }
            }
         }
      }*/


      // REMOVE all blocks in this cell without content + without neighbors with content
      // better to do it in the reverse order, as then blocks at the
      // end are removed first, and we may avoid copying extra data.
      if (doDeleteEmptyBlocks) {
         for (int block_index=pop.velocity_block_with_no_content_list->size()-1; block_index>=0; --block_index) {
            const vmesh::GlobalID blockGID = pop.velocity_block_with_no_content_list->at(block_index);
            #ifdef DEBUG_SPATIAL_CELL
            if (blockGID == invalid_global_id()) {
               cerr << "Got invalid block at " << __FILE__ << ' ' << __LINE__ << endl;
               exit(1);
            }
            #endif
            const vmesh::LocalID blockLID = get_velocity_block_local_id(blockGID,popID,timeclass);
            #ifdef DEBUG_SPATIAL_CELL
            if (blockLID == invalid_local_id()) {
               cerr << "Could not find block in " << __FILE__ << ' ' << __LINE__ << endl;
               exit(1);
            }
            #endif

            bool removeBlock = false;
            std::unordered_set<vmesh::GlobalID>::iterator it = neighbors_have_content.find(blockGID);
            if (it == neighbors_have_content.end()) {
               removeBlock = true;
            }

            if (removeBlock == true) {
               //No content, and also no neighbor have content -> remove
               //and increment rho loss counters
               const Real* block_parameters = get_block_parameters(popID,timeclass)+blockLID*BlockParams::N_VELOCITY_BLOCK_PARAMS;
               const Real DV3 = block_parameters[BlockParams::DVX]
                 * block_parameters[BlockParams::DVY]
                 * block_parameters[BlockParams::DVZ];
               Real sum=0;
               for (unsigned int i=0; i<WID3; ++i) {
                  sum += get_data(popID,timeclass)[blockLID*SIZE_VELBLOCK+i];
               }
               this->populations[popID].RHOLOSSADJUST += DV3*sum;

               // and finally remove block
               this->remove_velocity_block(blockGID,popID,timeclass);
            }
         }
      }

      // ADD all blocks with neighbors in spatial or velocity space (if it exists then the block is unchanged)
      for (std::unordered_set<vmesh::GlobalID>::iterator it=neighbors_have_content.begin(); it != neighbors_have_content.end(); ++it) {
         this->add_velocity_block(*it,popID);
      }
   }

   void SpatialCell::adjustSingleCellVelocityBlocks(const uint popID, bool doDeleteEmpty, const int timeclass) {
      debug_ghostpopulation_check(popID, timeclass);

      //neighbor_ptrs is empty, so we adjust only based on local velocity space.
      std::vector<SpatialCell*> neighbor_ptrs;
      update_velocity_block_content_lists(popID, timeclass);
      adjust_velocity_blocks(neighbor_ptrs,popID,doDeleteEmpty,timeclass);
   }

   void SpatialCell::addNewValuesToTrueMoments(const Real& rhom, const Real& rhoq, const std::array<Real, 3>& v, const std::array<Real, 6>& p, const Real& timestamp, bool overWrite) {

      if(overWrite == false && abs(this->timestamps.back()- timestamp) < 1e-6*P::dt){
         #ifdef DEBUG_TIMECLASSES
         std::cerr << __FILE__ << ":" << __LINE__ << ": same timestamps, not overwriting trueMom vectors" <<std::endl;
         #endif
         return;
      }
      std::rotate(this->trueRhom.begin(), this->trueRhom.begin() + 1, this->trueRhom.end());
      std::rotate(this->trueRhoq.begin(), this->trueRhoq.begin() + 1, this->trueRhoq.end());
      std::rotate(this->trueV.begin(), this->trueV.begin() + 1, this->trueV.end());
      std::rotate(this->trueP.begin(), this->trueP.begin() + 1, this->trueP.end());
      std::rotate(this->timestamps.begin(), this->timestamps.begin() + 1, this->timestamps.end());

      this->trueRhom.back() = rhom;
      this->trueRhoq.back() = rhoq;
      this->trueV.back() = v;
      this->trueP.back() = p;
      this->timestamps.back() = timestamp;
   }

   /*!
    Returns true if given velocity block has enough of a distribution function.
    Returns false if the value of the distribution function is too low in every
    sense in given block.
    Also returns false if given block doesn't exist or is an error block.
    */
   bool SpatialCell::compute_block_has_content(const vmesh::LocalID& blockLID,const uint popID, const int timeclass) const {
      #ifdef DEBUG_SPATIAL_CELL
      debug_population_blockLID_check(popID, blockLID, timeclass);
      const vmesh::GlobalID blockGID = get_population(popID, timeclass).vmesh->getGlobalID(blockLID);
      if (blockGID == invalid_global_id()) {
         std::cerr << "ERROR, popID " << popID << " found invalid GID " << blockGID << " for LID  "<< blockLID;
         std::cerr << __FILE__ << ":" << __LINE__ << std::endl;
         exit(1);
      }
      #endif

      if (blockLID == invalid_local_id()) {
         return false;
      }

      bool has_content = false;
      const Real velocity_block_min_value = getVelocityBlockMinValue(popID, timeclass);

      const Realf* block_data = get_data(blockLID, popID, timeclass);
      for (unsigned int i=0; i<WID3; ++i) {
         if (block_data[i] >= velocity_block_min_value) {
            has_content = true;
            break;
         }
      }

      return has_content;
   }

   /** Get maximum translation timestep for the given species.
    * @param popID ID of the particle species.
    * @return Maximum timestep calculated by the Vlasov translation.*/
   const Real& SpatialCell::get_max_r_dt(const uint popID) const {
      debug_population_check(popID);
      return populations[popID].max_dt[species::MAXRDT];
   }

   /** Get maximum acceleration timestep for the given species.
    * @param popID ID of the particle species.
    * @return Maximum timestep calculated by Vlasov acceleration.*/
   const Real& SpatialCell::get_max_v_dt(const uint popID) const {
      debug_population_check(popID);
      return populations[popID].max_dt[species::MAXVDT];
   }

   /** Get the current timeclass dt of this cell
    * @return local dt
   */
   const Real& SpatialCell::get_tc_dt() const {
      return P::timeclassDt[this->parameters[CellParams::TIMECLASS]];
   }

   int SpatialCell::get_tc() const {      
      return (int)this->parameters[CellParams::TIMECLASS];
   }

   bool SpatialCell::get_timeclass_turn_v() const {
      return get_timeclass_turn_v((int)this->parameters[CellParams::TIMECLASS]);
   }

   bool SpatialCell::get_timeclass_turn_v(int tc) const {
      // If on max timeclass, we propagate on each loop.
      int mod = 1 << (P::currentMaxTimeclass - (int)tc);
      bool ret;

      // if this is the initializing half step, we do propagate
      if (P::tc_leapfrog_init == false) {
         return true;
      }

      if(P::tc_propagate_mode_forward){
         ret = ((P::fractionalTimestep % mod) == 0); // the simple, not-very-leapfroggy mode
      }else{
         ret = ((P::fractionalTimestep % mod) == (int)(mod - 1));
      }

      return ret;
   }

   bool SpatialCell::get_timeclass_turn_r() const {
      return this->get_timeclass_turn_r((int)this->parameters[CellParams::TIMECLASS]);
   }

   bool SpatialCell::get_timeclass_turn_r(int timeclass) const {
      int mod = 1 << (P::currentMaxTimeclass - (int)timeclass);
      bool ret;
      ret = ((P::fractionalTimestep % mod) == 0); // the simple, not-very-leapfroggy mode
      return ret;
   }

   /* Check if the cell has native timeclass or any sort of timeclass ghost request
    * pinned to it.
    */
   bool SpatialCell::has_timeclass(const int timeclass) const{
      if (timeclass < 0 || 
         (int)this->parameters[CellParams::TIMECLASS] == timeclass ||
               this->requested_timeclass_ghosts.count(timeclass) > 0 ||
               this->requested_timeclass_copy_ghosts.count(timeclass) > 0 ||
               this->requested_timeclass_outer_ghosts.count(timeclass) > 0
         ){
            return true;
         } 
         else{
            return false;
         }
   }

   /* Check if the cell has native timeclass or any sort of timeclass ghost request
    * pinned to it.
    */
   bool SpatialCell::has_source_timeclass_tic(const int timeclass) const{
      if (timeclass < 0 || 
         (int)this->parameters[CellParams::TIMECLASS] == timeclass ||
               this->requested_timeclass_ghosts.count(timeclass) > 0 ||
               this->requested_timeclass_copy_ghosts.count(timeclass) > 0 ||
               this->requested_timeclass_outer_ghosts.count(timeclass) > 0
         ){
            return true;
         } 
         else{
            return false;
         }
   }

   /* Check if the cell has native timeclass or any sort of timeclass ghost request
    * pinned to it.
    */
   bool SpatialCell::has_source_timeclass_toc(const int timeclass) const{
      if (timeclass < 0 || 
         (int)this->parameters[CellParams::TIMECLASS] == timeclass ||
               this->requested_timeclass_ghosts.count(timeclass) > 0 ||
               this->requested_timeclass_copy_ghosts.count(timeclass) > 0
         ){
            return true;
         } 
         else{
            return false;
         }
   }

   /* Check if the cell has native timeclass or translation timeclass ghost request
    * pinned to it.
    */
   bool SpatialCell::has_active_timeclass_tic(const int timeclass) const{
      if (timeclass < 0 || 
         (int)this->parameters[CellParams::TIMECLASS] == timeclass ||
               this->requested_timeclass_ghosts.count(timeclass) > 0
         ){
            return true;
         } 
         else{
            return false;
         }
   }
   
   /* Check if the cell has native timeclass or translation timeclass ghost request
    * pinned to it.
    */
   bool SpatialCell::has_active_timeclass_toc(const int timeclass) const{
      if (timeclass < 0 || 
         (int)this->parameters[CellParams::TIMECLASS] == timeclass){
            return true;
         } 
         else{
            return false;
         }
   }
   
   bool SpatialCell::cellTimeclassIsCorrect() {

      Real cellDtLimit;
      if (this->parameters[CellParams::MAXVDT] != 0.0) {
         cellDtLimit = min(this->parameters[CellParams::MAXRDT], this->parameters[CellParams::MAXVDT] * P::maxSlAccelerationSubcycles);
      } else {
         cellDtLimit = this->parameters[CellParams::MAXRDT];
      }

      cellDtLimit *= P::vlasovSolverMaxCFL;

      // if we want to change cell timeclasses before the actual limit is reached
      if (P::dtUpdateModifier != 1.0) {
         if (P::dtUpdateModifier * cellDtLimit > P::timeclassDt[this->parameters[CellParams::TIMECLASS]]) {
            return true;
         } else {
            return false;
         }
      }

      if (cellDtLimit > P::timeclassDt[this->parameters[CellParams::TIMECLASS]]) {
         return true;
      } else {
         return false;
      }
   }

   bool SpatialCell::cellIsTimeclassRelevant() {

      // relevancy for acceleration
      if (!(this->parameters[CellParams::MAXVDT] != 0 &&
         (this->sysBoundaryFlag == sysboundarytype::NOT_SYSBOUNDARY ||
         (P::vlasovAccelerateMaxwellianBoundaries && this->sysBoundaryFlag == sysboundarytype::MAXWELLIAN)))) {
            return false;
         }

      // relevancy for translation
      if (!(this->sysBoundaryFlag == sysboundarytype::NOT_SYSBOUNDARY ||
         (this->sysBoundaryLayer == 1 && this->sysBoundaryFlag != sysboundarytype::NOT_SYSBOUNDARY))) {
            return false;
         }

      return true;
   }

   void SpatialCell::assignCellTimeclass() {

      if (P::currentMaxTimeclass == 0) {
         this->parameters[CellParams::TIMECLASS] = 0;
         this->parameters[CellParams::TIMECLASSDT] = this->get_tc_dt();
         return;
      }

      double baseTcDt = P::timeclassDt[P::currentMaxTimeclass];
      double cellMaxDt = 0.0;

      if (this->parameters[CellParams::MAXVDT] != 0.0) {
         cellMaxDt = min(this->parameters[CellParams::MAXRDT], this->parameters[CellParams::MAXVDT] * P::maxSlAccelerationSubcycles);
      } else {
         cellMaxDt = this->parameters[CellParams::MAXRDT];
      }

      // we want to use the mean of the two CFL limits, like how the base dt is set
      cellMaxDt *= 0.5 * (P::vlasovSolverMaxCFL + P::vlasovSolverMinCFL);

      if (this->cellIsTimeclassRelevant()) {
         assert(cellMaxDt > 0.0 && "cellMaxDt is zero, this should not happen");
         assert(baseTcDt > 0.0 && "baseTcDt is zero, this should not happen");
      }

      if (P::tcOverrideTimeclass > -1) {
         this->parameters[CellParams::TIMECLASS] = P::tcOverrideTimeclass;
         this->parameters[CellParams::TIMECLASSDT] = this->get_tc_dt();
         return;
      }

      if (this->sysBoundaryFlag == sysboundarytype::COPYSPHERE || 
         this->sysBoundaryFlag == sysboundarytype::IONOSPHERE ||
         this->sysBoundaryFlag == sysboundarytype::DO_NOT_COMPUTE) { // Copysphere and ionosphere cells always use the maximum timeclass
         this->parameters[CellParams::TIMECLASS] = P::currentMaxTimeclass;
         this->parameters[CellParams::TIMECLASSDT] = this->get_tc_dt();
         return;
      }

      // should this be a ceiling instead of floor??
      double dtdiff = int(log2((cellMaxDt * P::timeclassDomainModifier)/baseTcDt));
      int cellTimeClass = max(0.0,(P::currentMaxTimeclass) - max(0.0, dtdiff));

      this->parameters[CellParams::TIMECLASS] = cellTimeClass;
      this->parameters[CellParams::TIMECLASSDT] = this->get_tc_dt();
   }

   /** Get MPI datatype for sending the cell data.
    * @param cellID Spatial cell (dccrg) ID.
    * @param sender_rank Rank of the MPI process sending data from this cell.
    * @param receiver_rank Rank of the MPI process receiving data to this cell.
    * @param receiving If true, this process is receiving data.
    * @param neighborhood Neighborhood ID.
    * @return MPI datatype that transfers the requested data.*/
   std::tuple<void*, int, MPI_Datatype> SpatialCell::get_mpi_datatype(
                                                                      const CellID cellID,
                                                                      const int sender_rank,
                                                                      const int receiver_rank,
                                                                      const bool receiving,
                                                                      const int neighborhood
      ) {
         std::stringstream transfer;

      std::vector<MPI_Aint> displacements;
      std::vector<int> block_lengths;

      if (P::coalesceGhostComms) {
         // create datatype for actual data if we are in the first two
         // layers around a boundary, or if we send for the whole system
         if (this->mpiTransferEnabled && (SpatialCell::mpiTransferAtSysBoundaries==false ||
                                          this->sysBoundaryLayer ==1 || this->sysBoundaryLayer ==2 )) {
   
            //add data to send/recv to displacement and block length lists
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_LIST_STAGE1) != 0) {
               //first copy values in case this is the send operation
               transfer << "VEL_BLOCK_LIST_STAGE1 ";
   
               for (const auto& index : activePopIndices) {
                  const uint _activePopId = index.first;
                  const int _activeTimeclass = index.second;
                  Population& _pop = get_population(_activePopId, _activeTimeclass);
                  if (!receiving) {
                     _pop.N_blocks = get_velocity_blocks(_activePopId, _activeTimeclass)->size();
                  }

                  // send velocity block list size
                  displacements.push_back((uint8_t*) &(_pop.N_blocks) - (uint8_t*) this);
                  block_lengths.push_back(sizeof(vmesh::LocalID));
                  if (!receiving){
                     transfer << _pop.N_blocks;
                  }
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_LIST_STAGE2) != 0) {
               transfer << "VEL_BLOCK_LIST_STAGE2 ";
               for (const auto& index : activePopIndices) {
                  const uint _activePopId = index.first;
                  const int _activeTimeclass = index.second;
                  Population& _pop = get_population(_activePopId, _activeTimeclass);

				   // STAGE1 should have been done, otherwise we have problems...
                  if (receiving) {
                     //mpi_number_of_blocks transferred earlier
                     get_velocity_mesh(_activePopId, _activeTimeclass)->setNewSize(_pop.N_blocks);
                     transfer << _pop.N_blocks <<" set.";
      
                  } else {
                     //resize to correct size (it will avoid reallocation if it is big enough, I assume)
                     _pop.N_blocks = get_velocity_blocks(_activePopId, _activeTimeclass)->size();
                  }
                  
      
                  // send velocity block list
                  //if(populations[activePopID].vmesh->size() > 0) {
                  if(get_velocity_mesh(_activePopId, _activeTimeclass)->size() > 0) {
      
                     displacements.push_back((uint8_t*) get_velocity_mesh(_activePopId, _activeTimeclass)->getGrid()->data() - (uint8_t*) this);
                     block_lengths.push_back(sizeof(vmesh::GlobalID) * get_velocity_mesh(_activePopId, _activeTimeclass)->size());
                  } else {
                     displacements.push_back(0);
                     block_lengths.push_back(0);
                  }
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_WITH_CONTENT_STAGE1) !=0) {
               transfer << "VEL_BLOCK_WITH_CONTENT_STAGE1 ";
               for (const auto& index : activePopIndices) {
                  const uint _activePopId = index.first;
                  const int _activeTimeclass = index.second;
                  Population& _pop = get_population(_activePopId, _activeTimeclass);
   
                  if(!receiving){
                     transfer << _pop.velocity_block_with_content_list_size;
                  }
      
                  //Communicate size of list so that buffers can be allocated on receiving side
                  if (!receiving) {
                     _pop.velocity_block_with_content_list_size = _pop.velocity_block_with_content_list->size();
                  }
                  displacements.push_back((uint8_t*) &(_pop.velocity_block_with_content_list_size) - (uint8_t*) this);
                  block_lengths.push_back(sizeof(vmesh::LocalID));
               }
            }
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_WITH_CONTENT_STAGE2) !=0) {
               transfer << "VEL_BLOCK_WITH_CONTENT_STAGE2 ";
               for (const auto& index : activePopIndices) {
                  const uint _activePopId = index.first;
                  const int _activeTimeclass = index.second;
                  Population& _pop = get_population(_activePopId, _activeTimeclass);
   
   
                  if (receiving) {
                     _pop.velocity_block_with_content_list->resize(_pop.velocity_block_with_content_list_size);
                     transfer << _pop.velocity_block_with_content_list_size <<" foo.";
                  }
      
                  //velocity_block_with_content_list_size should first be updated, before this can be done (STAGE1)
                  if(_pop.velocity_block_with_content_list_size > 0) {
                     displacements.push_back((uint8_t*) _pop.velocity_block_with_content_list->data() - (uint8_t*) this);
                     block_lengths.push_back(sizeof(vmesh::GlobalID)*_pop.velocity_block_with_content_list_size);
                  } else {
                     displacements.push_back(0);
                     block_lengths.push_back(0);
                  }
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_DATA) !=0) {
               
               transfer << "VEL_BLOCK_DATA ";
               for (const auto& index : activePopIndices) {
                  const uint _activePopId = index.first;
                  const int _activeTimeclass = index.second;
                  Population& _pop = get_population(_activePopId, _activeTimeclass);
   
   
                  displacements.push_back((uint8_t*) get_data(_activePopId, _activeTimeclass) - (uint8_t*) this);
                  block_lengths.push_back(sizeof(Realf) * WID3 * _pop.N_blocks);
               }
            }
   
         }
      } 
      else {
         Population& pop = get_population(activePopID, activeTimeclass);
         // create datatype for actual data if we are in the first two
         // layers around a boundary, or if we send for the whole system
         if (this->mpiTransferEnabled && (SpatialCell::mpiTransferAtSysBoundaries==false ||
                                          this->sysBoundaryLayer ==1 || this->sysBoundaryLayer ==2 )) {
   
            //add data to send/recv to displacement and block length lists
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_LIST_STAGE1) != 0) {
               //first copy values in case this is the send operation
               if (!receiving) {
                  pop.N_blocks = get_velocity_blocks(activePopID, activeTimeclass)->size();
               }
   
               // send velocity block list size
               displacements.push_back((uint8_t*) &(pop.N_blocks) - (uint8_t*) this);
               block_lengths.push_back(sizeof(vmesh::LocalID));
               transfer << "VEL_BLOCK_LIST_STAGE1 ";
               if (!receiving){
                  transfer << pop.N_blocks;
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_LIST_STAGE2) != 0) {
               transfer << "VEL_BLOCK_LIST_STAGE2 ";
               // STAGE1 should have been done, otherwise we have problems...
               if (receiving) {
                  //mpi_number_of_blocks transferred earlier
                  get_velocity_mesh(activePopID, activeTimeclass)->setNewSize(pop.N_blocks);
                  transfer << pop.N_blocks <<" set.";
   
               } else {
                   //resize to correct size (it will avoid reallocation if it is big enough, I assume)
                   pop.N_blocks = get_velocity_blocks(activePopID,activeTimeclass)->size();
               }
   
               // send velocity block list
               //if(populations[activePopID].vmesh->size() > 0) {
               if(get_velocity_mesh(activePopID,activeTimeclass)->size() > 0) {
   
                  displacements.push_back((uint8_t*) get_velocity_mesh(activePopID,activeTimeclass)->getGrid()->data() - (uint8_t*) this);
                  block_lengths.push_back(sizeof(vmesh::GlobalID) * get_velocity_mesh(activePopID,activeTimeclass)->size());
               } else {
                  displacements.push_back(0);
                  block_lengths.push_back(0);
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_WITH_CONTENT_STAGE1) !=0) {
                  transfer << "VEL_BLOCK_WITH_CONTENT_STAGE1 ";
               if(!receiving){
                  transfer << this->velocity_block_with_content_list_size;
               }
   
               //Communicate size of list so that buffers can be allocated on receiving side
               if (!receiving) {
                  this->velocity_block_with_content_list_size = this->velocity_block_with_content_list->size();
               }
               displacements.push_back((uint8_t*) &(this->velocity_block_with_content_list_size) - (uint8_t*) this);
               block_lengths.push_back(sizeof(vmesh::LocalID));
            }
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_WITH_CONTENT_STAGE2) !=0) {
                     transfer << "VEL_BLOCK_WITH_CONTENT_STAGE2 ";
   
               if (receiving) {
                  this->velocity_block_with_content_list->resize(this->velocity_block_with_content_list_size);
                  transfer << this->velocity_block_with_content_list_size <<" foo.";
               }
   
               //velocity_block_with_content_list_size should first be updated, before this can be done (STAGE1)
               if(velocity_block_with_content_list_size > 0) {
                  displacements.push_back((uint8_t*) this->velocity_block_with_content_list->data() - (uint8_t*) this);
                  block_lengths.push_back(sizeof(vmesh::GlobalID)*this->velocity_block_with_content_list_size);
               } else {
                  displacements.push_back(0);
                  block_lengths.push_back(0);
               }
            }
   
            if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_DATA) !=0) {
                              transfer << "VEL_BLOCK_DATA ";
   
               displacements.push_back((uint8_t*) get_data(activePopID, activeTimeclass) - (uint8_t*) this);
               block_lengths.push_back(sizeof(Realf) * WID3 * pop.N_blocks);
            }
     

   
         }

      }

      if (this->mpiTransferEnabled && (SpatialCell::mpiTransferAtSysBoundaries==false ||
                                       this->sysBoundaryLayer ==1 || this->sysBoundaryLayer ==2 )) {
         // Copy particle species metadata
         if ((SpatialCell::mpi_transfer_type & Transfer::POP_METADATA) != 0) {
                        transfer << "POP_METADATA ";

            for (uint popID=0; popID<populations.size(); ++popID) {
               for (int timeclass=0; timeclass <= P::currentMaxTimeclass; ++timeclass){
                  displacements.push_back((uint8_t*) &(get_population(popID, timeclass).RHO) - (uint8_t*)this);
                  block_lengths.push_back(offsetof(spatial_cell::Population, N_blocks));
                  
                  // also send here the true moment vectors of the population
                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueRho.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueV.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * 3 * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueP.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * 6 * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTimestamp.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * P::tcInterpolationPoints);                  
                  
               }
            }
         }

         if ((SpatialCell::mpi_transfer_type & Transfer::NEIGHBOR_VEL_BLOCK_DATA) != 0) {
            transfer << "NEIGHBOR_VEL_BLOCK_DATA ";
            /*We are actually transferring the data of a
            * neighbor. The values of neighbor_block_data
            * and neighbor_number_of_blocks should be set in
            * solver.*/

            // Send this data only to ranks that contain face neighbors
            // this->neighbor_number_of_blocks has been initialized to 0, on other ranks it can stay that way.
            const set<int>& ranks = this->face_neighbor_ranks[neighborhood];
            if ( P::amrMaxSpatialRefLevel == 0 || receiving || ranks.find(receiver_rank) != ranks.end()) {

               for ( int i = 0; i < MAX_NEIGHBORS_PER_DIM; ++i) {
                  displacements.push_back((uint8_t*) this->neighbor_block_data[i] - (uint8_t*) this);
                  block_lengths.push_back(sizeof(Realf) * WID3 * this->neighbor_number_of_blocks[i]);
               }

            }
         }

         // send  spatial cell parameters
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_PARAMETERS)!=0){
            transfer << "CELL_PARAMETERS ";

            displacements.push_back((uint8_t*) &(this->parameters[0]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * CellParams::N_SPATIAL_CELL_PARAMS);

            // also send here the cell's true moment vector

            displacements.push_back((uint8_t*) this->trueRhom.data() - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * this->trueRhom.size());

            displacements.push_back((uint8_t*) this->trueRhoq.data() - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * this->trueRhoq.size());

            displacements.push_back((uint8_t*) this->trueV[0].data() - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 3 * this->trueV.size());

            displacements.push_back((uint8_t*) this->trueP[0].data() - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 6 * this->trueP.size());

            displacements.push_back((uint8_t*) this->timestamps.data() - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * this->timestamps.size());

         }

         // send spatial cell dimensions and coordinates
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_DIMENSIONS)!=0){
                        transfer << "CELL_DIMENSIONS ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::XCRD]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 6);
         }

         // send  BGBXVOL BGBYVOL BGBZVOL PERBXVOL PERBYVOL PERBZVOL
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_BVOL)!=0){
                        transfer << "CELL_BVOL ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::BGBXVOL]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 6);
         }

         // send RHOM, VX, VY, VZ
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_RHOM_V)!=0){
                        transfer << "CELL_RHOM_V ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::RHOM]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 4);
         }

         // send RHOM_DT2, VX_DT2, VY_DT2, VZ_DT2
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_RHOMDT2_VDT2)!=0){
                        transfer << "CELL_RHOMDT2_VDT2 ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::RHOM_DT2]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 4);
         }

         // send RHOQ
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_RHOQ)!=0){
                        transfer << "CELL_RHOQ ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::RHOQ]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real));
         }

         // send RHOQ_DT2
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_RHOQDT2)!=0){
                        transfer << "CELL_RHOQDT2 ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::RHOQ_DT2]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real));
         }

         // send  spatial cell BVOL derivatives
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_BVOL_DERIVATIVES)!=0){
                        transfer << "CELL_BVOL_DERIVATIVES ";

            displacements.push_back((uint8_t*) &(this->derivativesBVOL[0]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * bvolderivatives::N_BVOL_DERIVATIVES);
         }

         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_IOLOCALCELLID)!=0){
                        transfer << "CELL_IOLOCALCELLID ";

            displacements.push_back((uint8_t*) &(this->ioLocalCellId) - (uint8_t*) this);
            block_lengths.push_back(sizeof(uint64_t));
         }

         // send electron pressure gradient term components
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_GRADPE_TERM)!=0){
                        transfer << "CELL_GRADPE_TERM ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::EXGRADPE]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 3);
         }


         // send P tensor diagonal components
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_P)!=0){
                        transfer << "CELL_P ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::P_11]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 3);
         }

         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_PDT2)!=0){
                        transfer << "CELL_PDT2 ";

            displacements.push_back((uint8_t*) &(this->parameters[CellParams::P_11_DT2]) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * 3);
         }

         // send  sysBoundaryFlag
         if ((SpatialCell::mpi_transfer_type & Transfer::CELL_SYSBOUNDARYFLAG)!=0){
                        transfer << "CELL_SYSBOUNDARYFLAG ";

            displacements.push_back((uint8_t*) &(this->sysBoundaryFlag) - (uint8_t*) this);
            block_lengths.push_back(sizeof(uint));
            displacements.push_back((uint8_t*) &(this->sysBoundaryLayer) - (uint8_t*) this);
            block_lengths.push_back(sizeof(uint));
         }


         // Copy particle species metadata
         if ((SpatialCell::mpi_transfer_type & Transfer::POP_METADATA) != 0) {
                        transfer << "POP_METADATA ";

            for (uint popID=0; popID<populations.size(); ++popID) {
               for (int timeclass=0; timeclass <= P::currentMaxTimeclass; ++timeclass){
                  displacements.push_back((uint8_t*) &(get_population(popID, timeclass).RHO) - (uint8_t*)this);
                  block_lengths.push_back(offsetof(spatial_cell::Population, N_blocks));
                  
                  // also send here the true moment vectors of the population
                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueRho.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueV.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * 3 * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTrueP.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * 6 * P::tcInterpolationPoints);

                  displacements.push_back((uint8_t*) get_population(popID, timeclass).popTimestamp.data() - (uint8_t*)this);
                  block_lengths.push_back(sizeof(Real) * P::tcInterpolationPoints);                  
                  
               }
            }
         }

         // Refinement parameters
         if ((SpatialCell::mpi_transfer_type & Transfer::REFINEMENT_PARAMETERS) != 0){
                        transfer << "REFINEMENT_PARAMETERS ";

            displacements.push_back(reinterpret_cast<uint8_t*>(this->parameters.data() + CellParams::AMR_ALPHA1) - reinterpret_cast<uint8_t*>(this));
            block_lengths.push_back(sizeof(Real) * (CellParams::AMR_VORTICITY - CellParams::AMR_ALPHA1 + 1)); // This is just 4, but let's be explicit.
         }
         
         if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_PARAMETERS) !=0) {
                        transfer << "VEL_BLOCK_PARAMETERS ";

            displacements.push_back((uint8_t*) get_block_parameters(activePopID, activeTimeclass) - (uint8_t*) this);
            block_lengths.push_back(sizeof(Real) * size(activePopID, activeTimeclass) * BlockParams::N_VELOCITY_BLOCK_PARAMS);
         }
      }

      
      int my_rank;
      MPI_Comm_rank(MPI_COMM_WORLD,&my_rank);

      std::stringstream ss;
      ss << __FILE__ << ":" <<__LINE__ << " gathered datatype at " << my_rank << (receiving? ", receiving":", sending") <<". timeclass " << activeTimeclass << " cell " << cellID << " for Transfer of " << " (" << transfer.str() <<  "):\n";
      for (size_t i = 0; i < displacements.size();++i){
         ss << "d " << displacements[i] << " bl " << block_lengths[i] << " ";
      }
      ss << "\n";
      // std::cerr << ss.str();
      

      void* address = this;
      int count;
      MPI_Datatype datatype;

      if (displacements.size() > 0) {
         count = 1;
         MPI_Type_create_hindexed(
            displacements.size(),
            &block_lengths[0],
            &displacements[0],
            MPI_BYTE,
            &datatype
         );
      } else {
         count = 0;
         datatype = MPI_BYTE;
      }

      const bool printMpiDatatype = false;
      if (printMpiDatatype) {
         int mpiSize;
         int myRank;
         MPI_Type_size(datatype,&mpiSize);
         MPI_Comm_rank(MPI_COMM_WORLD,&myRank);
         cout << myRank << " get_mpi_datatype: " << cellID << " " << sender_rank << " " << receiver_rank << " " << mpiSize << ", Nblocks = " << populations[activePopID].N_blocks << ", nbr Nblocks =";
         for (uint i = 0; i < MAX_NEIGHBORS_PER_DIM; ++i) {
            const set<int>& ranks = this->face_neighbor_ranks[neighborhood];
            if ( receiving || ranks.find(receiver_rank) != ranks.end()) {
               cout << " " << this->neighbor_number_of_blocks[i];
            } else {
               cout << " " << 0;
            }
         }
         cout << " face_neighbor_ranks =";
         for (const auto& rank : this->face_neighbor_ranks[neighborhood]) {
            cout << " " << rank;
         }
         cout << endl;
      }

      return std::make_tuple(address,count,datatype);
   }

   /** Get random number generator data buffer.
    * @return Random number generator data buffer.*/
   //random_data* SpatialCell::get_rng_data_buffer() {
   //   return &rngDataBuffer;
   //}

   /** Get random number generator state buffer.
    * @return Random number generator state buffer.*/
   //char* SpatialCell::get_rng_state_buffer() {
   //   return rngStateBuffer;
   //}

   /**< Minimum value of distribution function in any phase space cell
    * of a velocity block for the block to be considered to have content.
    * @param popID ID of the particle species.
    * @return Sparse min value for this species.*/
   Real SpatialCell::getVelocityBlockMinValue(const uint popID, const int timeclass) const {
      return this->get_population(popID, timeclass).velocityBlockMinValue;
   }

   /** Prepares this spatial cell to receive the velocity grid over MPI.
    * At this stage we have received a new block list over MPI into
    * mpi_velocity_block_list, but the rest of the cell structures
    * have not been adapted to this new list. Here we re-initialize
    * the cell with empty blocks based on the new list.*/
   void SpatialCell::prepare_to_receive_blocks(const uint popID, const int timeclass) {
      get_velocity_mesh(popID, timeclass)->setGrid();
      get_velocity_blocks(popID, timeclass)->setNewSize(get_velocity_mesh(popID, timeclass)->size());

      Real* parameters = get_block_parameters(popID, timeclass);

      // Set velocity block parameters:
      for (vmesh::LocalID blockLID=0; blockLID<size(popID, timeclass); ++blockLID) {
         const vmesh::GlobalID blockGID = get_velocity_block_global_id(blockLID,popID, timeclass);
         get_velocity_mesh(popID, timeclass)->getBlockInfo(blockGID, parameters+BlockParams::VXCRD);
         parameters += BlockParams::N_VELOCITY_BLOCK_PARAMS;
      }
   }

   /** Set the particle species SpatialCell should use in functions that
    * use the velocity mesh.
    * @param popID Population ID.
    * @param timeclass Timeclass.
    * @return If true, the new species is in use.*/
   bool SpatialCell::setCommunicatedSpecies(uint popID, int timeclass) {
      #ifdef DEBUG_SPATIAL_CELL
      if (popID >= getObjectWrapper().particleSpecies.size()) {
         std::cerr << "ERROR, popID " << popID << " exceeds species.size() " << getObjectWrapper().particleSpecies.size() << " in ";
         std::cerr << __FILE__ << ":" << __LINE__ << std::endl;
         exit(1);
      }
      #endif

      activePopID = popID;
      activeTimeclass = timeclass;
      activePopIndices.clear();
      activePopIndices.push_back(std::make_pair(popID, timeclass));
      return true;
   }

   /** Set the particle species SpatialCell should use in functions that
    * use the velocity mesh.
    * @param pair(popID, timeclass) Population ID and timeclass.
    * @return If true, the new species is in use.*/
   bool SpatialCell::setCommunicatedSpecies(std::vector<std::pair<uint, int>> popIndices) {
      #ifdef DEBUG_SPATIAL_CELL
      for(auto index : popIndices){
         if (index.first >= getObjectWrapper().particleSpecies.size()) {
            std::cerr << "ERROR, popID " << index.first << " exceeds species.size() " << getObjectWrapper().particleSpecies.size() << " in ";
            std::cerr << __FILE__ << ":" << __LINE__ << std::endl;
            exit(1);
         }
      }
      #endif

      activePopIndices.clear();
      activePopIndices.assign(popIndices.begin(), popIndices.end());
      return true;
   }
   
   /** Set maximum translation timestep for a particle species.
    * This function is called during Vlasov translation.
    * @param popID ID of the particle species.
    * @param value New maximum timestep.*/
   void SpatialCell::set_max_r_dt(const uint popID,const Real& value) {
      debug_population_check(popID);
      populations[popID].max_dt[species::MAXRDT] = value;
      this->parameters[CellParams::MAXRDT] = min(parameters[CellParams::MAXRDT], value);
      for (auto& ghostPop:ghostPopulations){
         ghostPop.second.max_dt[species::MAXRDT] = value;
      }
   }

   /** Set maximum acceleration timestep for a particle species.
    * This function is called during Vlasov acceleration.
    * @param popID ID of the particle species.
    * @param value New maximum timestep.*/
   void SpatialCell::set_max_v_dt(const uint popID,const Real& value) {
      debug_population_check(popID);
      populations[popID].max_dt[species::MAXVDT] = value;
      this->parameters[CellParams::MAXVDT] = min(parameters[CellParams::MAXVDT], value);
      for (auto& ghostPop:ghostPopulations){
         ghostPop.second.max_dt[species::MAXVDT] = value;
      }
   }

   /**  Purges extra capacity from block vectors. It sets size to
    * num_blocks * block_allocation_factor (if capacity greater than this),
    * and also forces capacity to this new smaller value.
    * @return True on success.*/
   bool SpatialCell::shrink_to_fit() {
      bool success = true;

      for (size_t p=0; p<populations.size(); ++p) {
         const vmesh::LocalID amount
            = 2 + get_velocity_blocks(p)->size()
            * get_velocity_blocks(p)->getBlockAllocationFactor();

         // Allow capacity to be a bit larger than needed by number of blocks, shrink otherwise
         if (get_velocity_blocks(p)->capacity() > amount ) {
            if (get_velocity_blocks(p)->setNewCapacityShrink(amount) == false) {
               success = false;
            }
         }

      }

      for (auto tc: get_all_ghosts()){
         for (size_t p=0; p<populations.size(); ++p) {
            const vmesh::LocalID amount
               = 2 + get_velocity_blocks(p, tc)->size()
               * get_velocity_blocks(p, tc)->getBlockAllocationFactor();

            // Allow capacity to be a bit larger than needed by number of blocks, shrink otherwise
            if (get_velocity_blocks(p, tc)->capacity() > amount ) {
               if (get_velocity_blocks(p, tc)->setNewCapacityShrink(amount) == false) {
                  success = false;
               }
            }

         }
      }
      return success;
   }

   /** Update the two lists containing blocks with content, and blocks without content.
    * @see adjustVelocityBlocks */
   void SpatialCell::update_velocity_block_content_lists(const uint popID, const int timeclass) {
      debug_ghostpopulation_check(popID, timeclass);
      Population& pop = get_population(activePopID, activeTimeclass);
      pop.velocity_block_with_content_list->clear();
      pop.velocity_block_with_no_content_list->clear();

      for (vmesh::LocalID block_index=0; block_index<get_velocity_mesh(popID,timeclass)->size(); ++block_index) {
         const vmesh::GlobalID globalID = get_velocity_mesh(popID,timeclass)->getGlobalID(block_index);
         if (compute_block_has_content(block_index,popID,timeclass)){
            pop.velocity_block_with_content_list->push_back(globalID);
         } else {
            pop.velocity_block_with_no_content_list->push_back(globalID);
         }
      }
   }

   void SpatialCell::printMeshSizes() {
      cerr << "SC::printMeshSizes: for cell " << get_cellid() << endl;
      for (size_t p=0; p<populations.size(); ++p) {
         cerr << "\t pop " << p << " " << get_velocity_mesh(p)->size() << ' ' << get_velocity_blocks(p)->size() << endl;
      }
      for (auto tc: requested_timeclass_ghosts) {
         cerr << "\t timeclass " << tc << endl;
         for (size_t p=0; p<populations.size(); ++p) {
            cerr << "\t\t pop " << p << " " << get_velocity_mesh(p, tc)->size() << ' ' << get_velocity_blocks(p, tc)->size() << endl;
         }
      }
   }

   /** Updates minValue based on algorithm value from parameters (see parameters.cpp).
    * @param popID ID of the particle species.*/
   void SpatialCell::updateSparseMinValue(const uint popID, const int timeclass) {

      species::Species& population = getObjectWrapper().particleSpecies[popID];

      if ( population.sparseDynamicAlgorithm == 1 || population.sparseDynamicAlgorithm == 2 ) {
         // Linear algorithm for the minValue: y=kx+b
         const Real k = (population.sparseDynamicMinValue2 - population.sparseDynamicMinValue1) / (population.sparseDynamicBulkValue2 - population.sparseDynamicBulkValue1);
         const Real b = population.sparseDynamicMinValue1 - k * population.sparseDynamicBulkValue1;
         Real x;
         if ( population.sparseDynamicAlgorithm == 1 ) {
            x = this->get_population(popID,timeclass).RHO;
         } else {
            x = this->get_number_of_velocity_blocks(popID, timeclass);
         }
         const Real newMinValue = k*x+b;
         if( newMinValue < population.sparseDynamicMinValue1 ) { // Compare against the min minValue
            get_population(popID,timeclass).velocityBlockMinValue = population.sparseDynamicMinValue1;
         } else if( newMinValue > population.sparseDynamicMinValue2 ) { // Compare against the max minValue
            get_population(popID,timeclass).velocityBlockMinValue = population.sparseDynamicMinValue2;
         } else {
            get_population(popID,timeclass).velocityBlockMinValue = newMinValue;
         }
         return;
      } else {
         get_population(popID,timeclass).velocityBlockMinValue = getObjectWrapper().particleSpecies[popID].sparseMinValue;
         return;
      }
      return;
   }

} // namespace spatial_cell
