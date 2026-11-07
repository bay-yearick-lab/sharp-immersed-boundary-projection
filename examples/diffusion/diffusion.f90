module diffusion
   implicit none

end module diffusion

program main
   use variabling
   use diffusion
   use string
   use commanding
   use parsing
   use parallel
   use timing
   use ticing
   use tasking
   use solver_framework
!  use vtking
   use time_info
   use gridding
   use checkpointing
   use multiphasing
   use velocity
   use ccscalar_explicit
   implicit none

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscsysdef.h>
#  include <finclude/petscdmdef.h>
#  include <finclude/petscdmdadef.h>
#  include <finclude/petscvecdef.h>
#  include <finclude/petsckspdef.h>
#else
#  include <petsc/finclude/petscsysdef.h>
#  include <petsc/finclude/petscdmdef.h>
#  include <petsc/finclude/petscdmdadef.h>
#  include <petsc/finclude/petscvecdef.h>
#  include <petsc/finclude/petsckspdef.h>
#endif

   DM :: DA
   KSP :: solver

   integer :: ierr
   character(len=str_medium) :: filename
   character(len=str_medium) :: strttype
   character(len=str_medium) :: strtprfx
!  character(len=str_medium) :: fileprfx
   character(len=str_medium) :: config
   character(len=str_long)   :: task
   character(len=str_medium) :: buf

   type(grid_t) :: grid
   type(cutcell_t) :: cc

   type(log_l) :: logs
   type(timer_l) :: timers
   type(cfl_l) :: cfls
   type(var_l) :: vars
!  type(var_l) :: ovars
!  type(shape_l) :: shapes

!  real(WP), dimension(:,:,:), pointer :: sc
!  real(WP), dimension(:,:,:), allocatable :: sc
   type(timer_t), pointer :: timer => null()

   type(log_t), pointer :: timers_log => null()
   type(log_t), pointer :: cfls_log => null()

   type(tic_t), pointer :: restart_tic

!  type(multiphase_t) :: mx
   type(uvw_t) :: uvw

   logical :: replace_
   real(WP) :: freq, mytime
!  integer :: size

! === Initialization === !
   call parallel_init(ierr)
   if (ierr.gt.0) goto 01

   ! This should appear in log file
!  call display('Git branch: ' // trim(GIT_BRANCH))
!  call display('Git commit: ' // trim(GIT_COMMIT_HASH))

   call cmd_getarg(1,filename,ierr)
   if (ierr.gt.0) goto 01
   call parser_init
   call parser_parsefile(filename)
   if (ierr.gt.0) goto 01

   call parser_read('Configuration', config)
   if (ierr.gt.0) goto 01

   call io_init(ierr)
   if (ierr.gt.0) goto 01

   ! Local timer
   allocate(timer)
   call timer_init(timer,'total')
   call timer_start(timer)

   ! Monitoring
   call list_init(logs)
   call list_init(timers)
   call list_init(cfls)
   call list_init(vars)

   ! Grid
   call grid_options_set(grid, ierr)
   call grid_init(grid, ierr)
!  grid => grid_new(ierr)

   ! Set options
!  call multiphase_options_set(mx, IB_MX_DYNAMIC, ierr)

   ! Register variables
   call velocity_vars_alloc(uvw, grid, vars)
!  call multiphase_vars_alloc(mx, grid, vars)
   call var_alloc(grid, cc%sc, 'scalar', IB_CENTER_CELL, vars)
!!!   call cc_init(cc, grid, cfls, vars, uvw)
   ! Start file
!  call parser_read('I/O start type', strttype, 'HDF5')
!  call parser_read('I/O start prefix', fileprfx)
   !call parser_read('I/O start file', filename)
!  call checkpoint_read(fileprfx, strttype, grid, vars, ierr) ! Now we know what time it is
   ! call checkpoint_read_h5(filename, grid, vars, ierr)

   ! Restart file(s)
   call parser_read('I/O restart type', strttype, 'HDF5')
   call parser_read('I/O restart prefix', strtprfx)
   call parser_read('I/O restart replace', replace_, .false.)
   call parser_read('I/O restart frequency', freq)
   restart_tic => tic_new(time, freq)

! --- Solvers ---

   call time_init(ierr)
   if (ierr.gt.0) goto 01

   call velocity_init(uvw, grid, logs, timers, cfls, ierr)
   if (ierr.gt.0) goto 01

   call velocity_define(uvw, grid, 0.0_WP)
   call cc_init(cc, grid, cfls, vars, uvw, DA, ierr)
!  mx => multiphase_new(grid, 'dynamic', vars, logs, timers, cfls, ierr)
!  call multiphase_dynamic_init(mx, grid, logs, timers, cfls, ierr)
!  call multiphase_init(grid, logs, timers, cfls, ierr)
!   if (ierr.gt.0) goto 01

! --- Monitor ---

   ! Timing
   call timer_stop(timer)

   ! Timers logging
   timers_log => timers_to_log_new(timers, timer, 'timer', LOG_FREQ_TIMESTEP)
   call logs%append(timers_log)
!  timers_log => timers_log_add(timers, timer, logs, 'timer')
   call timers_to_log(timers_log, timers, timer)

   ! CFLs logging
   cfls_log => cfls_to_log_new(cfls, 'cfl')
   call logs%append(cfls_log)
!  call cfls_to_log(cfls, cfls_log)

   ! Logs dumping
   call cmd_mkdir(LOG_DEFAULT_DIRECTORY, ierr)
   call logs_execute(logs, log_open)
   call logs_execute(logs, log_dump_header)
   call logs_execute(logs, log_dump_timestep)
   call logs_execute(logs, log_flush)

   call sc_transport_cfl(cc, grid, uvw)

   call predict_timestep(cfls)! Shouldn't this be before?
   if (ierr.gt.0) goto 01

   call scalar_metric_init(uvw, cc, grid, DA, ierr)

   if (cc%simulation .eq. CC_DIFFUSION) then
      call diffusion_crank_init(grid, cc, uvw, DA, solver, ierr)
   else
!    call convection_crank_init(grid, cc, uvw, DA, solver, ierr)
     call convection_backwardeuler_init(grid, cc, uvw, DA, solver, ierr)
   end if

   if (ierr.gt.0) goto 01
! === Work === !

   do while (.not.done(task))
      task = ''

      ! Macro-timing
      call timer_reset(timer)
      call timer_start(timer)

      ! Micro-timing
      call timers_execute(timers, timer_reset)

      call velocity_define(uvw, grid, time + 0.5_WP * dt)
      if (ierr.gt.0) goto 01

      call sc_transport_cfl(cc, grid, uvw)
      if (ierr.gt.0) goto 01

      ! Time-stepping
      call predict_timestep(cfls)! Shouldn't this be before?
      ntime = ntime + 1
      time  = time + dt

! --- PRESTEP --- !

!      call multiphase_prestep(mx, ierr)

! --- STEP --- !


!      call multiphase_step(mx, grid, uvw, err)
!      if (ierr.gt.0) goto 01

      call explicit(grid, cc, uvw, DA, solver, ierr)
      if (ierr.gt.0) goto 01

! --- POSTSTEP --- !

      ! Task
      task = task_inquire('control', ierr)

      if (toc(restart_tic, time) .or. trim(task).eq.'SAVE') then
!        call checkpoint_write(strtprfx, strttype, grid, vars, ierr, &
!                                                 replace=replace_)
         filename = trim(strtprfx)
         if (.not.replace_) then
            write(buf,'(es12.5)') time
            filename = trim(filename) // trim(adjustl(buf))
         end if
         filename = trim(filename) // '.h5'

         call checkpoint_write_h5(filename, grid, time, dt, vars, ierr)
      end if


      ! This is where we should do the extra work (PLIC, blobs, ...)
!    call multiphase_poststep(mx, grid, ierr)

      ! Macro-timing
      call timer_stop(timer)

      ! Monitoring
      call timers_to_log(timers_log, timers, timer)
!     call timers_log_send(timers, timer, timers_log)
      call cfls_to_log(cfls_log, cfls)
!     call cfls_log_send(cfls, cfls_log)
      call logs_execute(logs, log_dump_timestep)
      call logs_execute(logs, log_flush)

   end do

   call error_cal(cc, grid, ierr)

! === Termination === !

!   call multiphase_free(mx, ierr)
!  deallocate(mx) ; nullify(mx)

!  call checkpoint_write(strtprfx, strttype, grid, vars, ierr, &
!                                           replace=replace_)
   filename = trim(strtprfx) // '.h5'
   call checkpoint_write_h5(filename, grid, time, dt, vars, ierr)

   call logs_execute(logs, log_close)
   if (ierr.gt.0) goto 01

   call vars_free(vars)!, .false.)
   call cfls_free(cfls)!, .false.)
   call timers_free(timers)
   call logs_free(logs)
!  call vars_free(vars)
!  call cfls_free(cfls)
!  call timers_free(timers)
!  call logs_free(logs)

   call tic_free(restart_tic, ierr)
   deallocate(restart_tic) ; nullify(restart_tic)

   call grid_free(grid, ierr)

   call io_free(ierr)
   if (ierr.gt.0) goto 01

 01 call parallel_free(ierr)

end program main

! vim: set ts=3 sw=3 sts=3:
