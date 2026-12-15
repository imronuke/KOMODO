module constants

   ! Fixed parameters shared across KOMODO modules.
   ! This module must not use any other KOMODO module, so that every module can use it.

   use, intrinsic :: iso_fortran_env, only: int64

   implicit none

   private

   public :: HDF5_MEMORY_BUDGET, MAX_CHUNK_STEPS

   ! HDF5 output groups consecutive steps into one compressed chunk per quantity.
   ! Steps per chunk = min(HDF5_MAX_CHUNK_STEPS, expected steps, HDF5_MEMORY_BUDGET / bytes per step),
   integer(int64), parameter :: HDF5_MEMORY_BUDGET = 128_int64 * 1024_int64 * 1024_int64   ! bytes
   integer, parameter :: MAX_CHUNK_STEPS = 32

end module constants
