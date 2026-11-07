#include "config.h"

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscsysdef.h>
#  include <finclude/petscdmdef.h>
#  include <finclude/petscdmdadef.h>
#else
#  include <petsc/finclude/petscsysdef.h>
#  include <petsc/finclude/petscdmdef.h>
#  include <petsc/finclude/petscdmdadef.h>
#endif

module ibpmdriver
   use precision
   use string
   use commanding
   use parsing
   use messaging
   use parallel
   use timing
   use ticing
   use tasking
   use io
   use solver_framework
   use time_info
   use gridding
   use checkpointing
   use shaping
   use ibpming
   use petscsys
   use petscdm
   use petscdmda
   use lattice
   use flow
   use cfling
   use velocity
   use fld1st
   use discretizing

contains

#undef __FUNCT__
#define __FUNCT__ "driver_init"
   subroutine driver_init(ib, ctx, ltx, cfls, uvw, temp_cfl, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(base_t) :: ctx
      type(lattices_t) :: ltx
      type(cfl_l) :: cfls
      type(cfl_t) ,pointer :: temp_cfl
      type(var_t), target :: uvw

      ! local variables
      integer :: ierr
      character(len=str_medium) :: filename
      character(len=str_medium) :: str

      ! petsc variables
      PetscReal :: t
      PetscInt, parameter :: D = 3

      ! init MPI
      call new_parallel_init(ctx, ierr)
      IB_ASSERT(ierr.ne.0, "could not initialize parallel environment")

      call precision_init(ierr)
      call MPI_Comm_dup(ctx%comm, PETSC_COMM_WORLD, ierr);IB_CHECK_MPI(ierr)
      call PetscInitialize(PETSC_NULL_CHARACTER, ierr);IB_CHECK_PETSC(ierr)

      ! read config filename from the command line arguments
      call cmd_getarg(1, filename, ierr)
      IB_ASSERT(ierr.ne.0, "could not get command line arguments")

      ! parse the configuration file
      call new_parser_init(global_parser, ctx, ierr)
      call parser_read(global_parser, filename, ierr)
      IB_ASSERT(ierr.ne.0, "could not read configuration file")

      ! initialize grid
      call lattices_init(global_parser, ltx, ierr)

      ! initialize time
      time = 0.0_WP
      call time_init(ierr)

      call list_init(cfls)

      ! allocate velocity array into petsc format
      str = "Velocity"
      call fld1st_init(ltx, 1, str, uvw, ierr);IB_CHECK(ierr)

      ! update velocity field
      call parser_set(global_parser, "Velocity", "Time", t)
      call fld1st_set(global_parser, "Velocity", ltx, uvw, ierr)

      temp_cfl => cfl_new(label="ibpm", state = CFL_NOT_SET)
      call cfls%append(temp_cfl)

      ! initialize scalar value
      call ibpm_init(ib, ltx, uvw, ierr)

      ! get dt
      call ibpm_cfl(ib, ltx, uvw, temp_cfl, ierr)
      call predict_timestep(cfls)

      ! spatial operators
      call face_area_init(ib, ltx, uvw, ierr)
      call divergence(ib, ltx, uvw, ierr)
      call gradient(ib, ltx, uvw, ierr)

      ! verify spatial operators by mms
     call assemble_two_divergence(ib, ltx, uvw, ierr)
!     call verify_div3(ib, ltx, uvw, ierr)
!     call verify_div2(ib, ltx, uvw, ierr)
!     call verify_div1(ib, ltx, uvw, ierr)
!     call assemble_one_gradient(ib, ltx, uvw, ierr)
!     call verify_e333(ib, ltx, uvw, ierr)
!     call verify_e332(ib, ltx, uvw, ierr)
!     call verify_e331(ib, ltx, uvw, ierr)
!     call verify_e233(ib, ltx, uvw, ierr)
!     call verify_e232(ib, ltx, uvw, ierr)
!     call verify_e223(ib, ltx, uvw, ierr)
!     call verify_e222(ib, ltx, uvw, ierr)
!     call verify_e221(ib, ltx, uvw, ierr)
!     call verify_e211(ib, ltx, uvw, ierr)
!     call verify_null_matrix(ib, ltx, uvw, ierr)
!     call verify_e133(ib, ltx, uvw, ierr)
!     call verify_e131(ib, ltx, uvw, ierr)
!     call verify_e122(ib, ltx, uvw, ierr)
!     call verify_e121(ib, ltx, uvw, ierr)
!     call verify_e113(ib, ltx, uvw, ierr)
!     call verify_e112(ib, ltx, uvw, ierr)
!     call verify_e111(ib, ltx, uvw, ierr)
!     call verify_index_of_mapping(ib, ltx, uvw, ierr)
!     call verify_grad_of_scalar(ib, ltx, uvw, ierr)
!     call verify_viscous_grad_of_phi(ib, ltx, uvw, ierr)
!     call convective_grad(ib, ltx, uvw, ierr)
!     call divergence_assembly(ib, ltx, uvw, ierr)

      ! crank-nicolson initialization (requires dt)
!!!   call cn_init(ib, ltx, uvw, ierr)
!!!   call backwardeuler_init(ib, ltx, ierr)


      ib%iter = 0

      ierr = 0
      return

   end subroutine driver_init


#undef __FUNCT__
#define __FUNCT__ "driver_step"
   subroutine driver_step(ib, ltx, cfls, uvw, temp_cfl, ierr)
      use tasking
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(cfl_l) :: cfls
      type(cfl_t), pointer :: temp_cfl
      type(var_t), target :: uvw

      ! local variables
      character(len=str_medium) :: buffer
      character(len=str_long) :: task
      integer :: ierr

!!!   do while (abs(time- max_time) .gt. 1.0E-10_WP)
      do while (.not. done(task) )

         call ibpm_cfl(ib, ltx, uvw, temp_cfl, ierr)
         call predict_timestep(cfls)

         ! update time step
         IB_ASSERT(fzero(dt), "dt is 0")

         ! update scalar value with numerical scheme
      call cn_step(ib, ltx, uvw, ierr)
!!!      call forwardeuler_step(ib, ltx, ierr)
!!!      call backwardeuler_step(ib, ltx, ierr)
!!!      call ab2_step(ib, ltx, ierr)

         ! checking spatial operators
!!!      call gradient(ib, ltx, uvw, ierr)
!!!      call divergence(ib, ltx, uvw, ierr)
!!!      call lap(ib, ltx, uvw, ierr)

         ! advance iteration count and time
         ntime = ntime + 1
         time  = time + dt

         write(buffer, "(A1, I5, A7, F13.7, A10, F13.7)") "[", ntime, "] t = ", time, "dt = ", dt
         IB_GLOBAL_ESSENTIAL(buffer)

      end do

      ierr = 0
      return
   end subroutine driver_step

end module ibpmdriver

#undef __FUNCT__
#define __FUNCT__ "main"
program main
   use ibpmdriver
   use mmsing
   implicit none

   ! local variables
   type(ibpm_t) :: ib
   type(base_t) :: ctx
   type(lattices_t) :: ltx
   type(cfl_l), target :: cfls
   type(cfl_t), pointer :: temp_cfl
   type(var_t), target :: uvw
   integer :: ierr

   call driver_init(ib, ctx, ltx, cfls, uvw, temp_cfl, ierr)
!   call driver_step(ib, ltx, cfls, uvw, temp_cfl, ierr)

   if (ib%pressure_update_type .eq. VISCOUS_CORRECTED_UPDATE) then
      call find_final_pressure(ib, ltx, ierr)
      print*, "This is the improved update"
   end if

   call check_divergence_free(ib, ltx, uvw, ierr)

   call error_cal(ib, ltx, ierr)
   call new_parallel_free(ctx, ierr)

   ierr = 0
   return
end program main

! vim: set ts=3 sw=3 sts=3:
