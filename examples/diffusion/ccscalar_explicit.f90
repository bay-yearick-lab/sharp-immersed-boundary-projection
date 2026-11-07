#include "config.h"

module ccscalar_explicit
   use parallel
   use cutcelling
   use cutcell_types
   use cfling
   implicit none

   real(WP), dimension(9) :: buf1, buf2
   real(WP) :: cor
   integer  :: iter

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscsysdef.h>
#  include <finclude/petscdmdef.h>
#  include <finclude/petscdmdadef.h>
#  include <finclude/petscvecdef.h>
#  include <finclude/petsckspdef.h>
#  include <finclude/petscpc.h>
#  include <finclude/petscksp.h>
#  include <finclude/petscpctypes.h>
#else
#  include <petsc/finclude/petscsysdef.h>
#  include <petsc/finclude/petscdmdef.h>
#  include <petsc/finclude/petscdmdadef.h>
#  include <petsc/finclude/petscvecdef.h>
#  include <petsc/finclude/petsckspdef.h>
#  include <petsc/finclude/petscksp.h>
#  include <petsc/finclude/petscpc.h>
#endif

contains

   subroutine sc_transport_cfl(cc, grid, uvw)
      use velocity
      use timing
      use parsing
      implicit none

      type(uvw_t) :: uvw
      type(grid_t) :: grid
      type(cutcell_t) :: cc

      integer :: i, j, k, ierr
      real(WP) :: global_cfl, cfl
      real(WP) :: udotn, C

      cfl = 0.0_WP
      cc%D = 1.0_WP

      do k = grid%kmin_, grid%kmax_
         do j = grid%jmin_, grid%jmax_
            do i = grid%imin_, grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) cycle

               select case (cc%simulation)
               case (CC_UPWIND_ADVECTION, CC_LAX_ADVECTION)

                  udotn =    ( uvw%U(i+1,j,k) * cc%Ax(i+1,j,k) - uvw%U(i,j,k) * cc%Ax(i,j,k)   &
                             + uvw%V(i,j+1,k) * cc%Ay(i,j+1,k) - uvw%V(i,j,k) * cc%Ay(i,j,k)   &
                             + uvw%W(i,j,k+1) * cc%Az(i,j,k+1) - uvw%W(i,j,k) * cc%Az(i,j,k) )

                  cfl = max(cfl, max(  uvw%U(i  ,j  ,k  ), 0.0_WP) * (cc%Ax(i  ,j,k)/cc%V(i,j,k)) &
                               + max( -uvw%U(i+1,j  ,k  ), 0.0_WP) * (cc%Ax(i+1,j,k)/cc%V(i,j,k)) &
                               + max(  uvw%V(i  ,j  ,k  ), 0.0_WP) * (cc%Ay(i,j  ,k)/cc%V(i,j,k)) &
                               + max( -uvw%V(i  ,j+1,k  ), 0.0_WP) * (cc%Ay(i,j+1,k)/cc%V(i,j,k)) &
                               + max(  uvw%W(i  ,j  ,k  ), 0.0_WP) * (cc%Az(i,j,k  )/cc%V(i,j,k)) &
                               + max( -uvw%W(i  ,j  ,k+1), 0.0_WP) * (cc%Az(i,j,k+1)/cc%V(i,j,k)) &
                               + abs(  udotn / cc%V(i,j,k)) )
               case (CC_DIFFUSION)

                  C = sqrt ( (cc%Ax(i+1,j,k) - cc%Ax(i,j,k))**2 &
                           + (cc%Ay(i,j+1,k) - cc%Ay(i,j,k))**2 &
                           + (cc%Az(i,j,k+1) - cc%Az(i,j,k))**2 )

                  cfl = max(cfl, 2.0_WP * cc%D * (cc%Ax(i,j,k)/cc%V(i,j,k))**2  &
                               + 2.0_WP * cc%D * (cc%Ay(i,j,k)/cc%V(i,j,k))**2  &
                               + 2.0_WP * cc%D * (cc%Az(i,j,k)/cc%V(i,j,k))**2  &
                               + abs(2.0_WP * cc%D * (C / cc%V(i,j,k))**2) )

               end select
            end do
         end do
      end do

      cfl = cfl * dt
      call parallel_max(cfl, global_cfl)

      call cfl_set(cc%cfl, state=SET, val=global_cfl)

      ierr = 0
      return
   end subroutine sc_transport_cfl

   subroutine cc_init(cc, grid, cfls, vars, uvw, DA, ierr)
      use geotools_types
      use shaping
      use petscing
      implicit none
#include "petsc/finclude/petscmatdef.h"
#include "petsc/finclude/petscdmdadef.h"

      DM :: DA

      type(var_l) :: vars
      type(grid_t) :: grid
      type(cutcell_t) :: cc
      type(cfl_l) :: cfls
      type(shape_l) :: shapes
      type(uvw_t) :: uvw
      integer  :: i, j, k
      integer :: ierr
      real(WP), dimension(3) :: x

      allocate(cc%sol    (grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))
      allocate(cc%rhs    (grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))
      allocate(cc%source (grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))
!     allocate(cc%DIFF   (grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))
      allocate(cc%CONV   (grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))

      ! MUSCL slope limiters
      allocate(cc%sigma_x(grid%imino_:grid%imaxo_,grid%jmino_:grid%jmaxo_,grid%kmino_:grid%kmaxo_))
      allocate(cc%sigma_y(grid%imino_:grid%imaxo_,grid%jmino_:grid%jmaxo_,grid%kmino_:grid%kmaxo_))
      allocate(cc%sigma_z(grid%imino_:grid%imaxo_,grid%jmino_:grid%jmaxo_,grid%kmino_:grid%kmaxo_))

      ! AB2
      allocate(cc%CONVminus(grid%imin_:grid%imax_,grid%jmin_:grid%jmax_,grid%kmin_:grid%kmax_))
      allocate(cc%scminus1 (grid%imino_:grid%imaxo_,grid%jmino_:grid%jmaxo_,grid%kmino_:grid%kmaxo_))
      allocate(cc%scminus2 (grid%imino_:grid%imaxo_,grid%jmino_:grid%jmaxo_,grid%kmino_:grid%kmaxo_))

      ! --- Define shape
      call list_init(shapes)
      call shaping_read(grid, shapes, ierr)

      call PETSc_init(grid, ierr)
      call PETSc_DA_init(DA, grid, ierr)

      ! allocate and initialize

      call cutcell_vars_alloc(cc, grid, vars)
      call cutcell_init(cc, grid, ierr)

      ! project shapes

      call cutcell_shapes_project(cc, grid, shapes, ierr)

      ! threshold and mask

      call cutcell_mask_threshold(cc, grid, ierr)


      ! setup advection specific CFL condition
      cc%cfl => cfl_new(label='sc_cfl', state=NOT_SET)
      call cfls%append(cc%cfl)

      do k=grid%kmino_,grid%kmaxo_
         do j=grid%jmino_,grid%jmaxo_
            do i=grid%imino_,grid%imaxo_

               if (cc%mask(i,j,k) .eq. CC_EMPTY) then

                  cc%sc(i,j,k) = 0.0_WP
               else

                  x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
                  if (cc%mask(i,j,k).eq.CC_MIXED) &
                  x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

                  ! Initial Conditions
              !    cc%sc(i,j,k) = exp(-100.0_WP * (grid%xm(i)**2 + grid%ym(j)**2 + grid%zm(k)**2))
              !    cc%sc(i,j,k) = scalar(grid, x)
                   cc%sc(i,j,k) = 1.0_WP

               end if

            end do
         end do
      end do

      ! operators

      call scalar_init(cc, grid, DA, uvw, ierr)

      iter = 0

      ierr =0
      return

   end subroutine cc_init

   subroutine explicit(grid, cc, uvw, DA, solver, ierr)
      use timing
      use time_info
      use cfling
      use variabling
      use velocity
      use fileio
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscdmda.h90"

      type(grid_t) :: grid
      type(cutcell_t) :: cc
      type(uvw_t) :: uvw

      integer, intent(out) :: ierr

      !<TEST>!
      real(WP) :: V, A, flx

      DM :: DA
      KSP :: solver


      select case (cc%simulation)
      case (CC_UPWIND_ADVECTION, CC_LAX_ADVECTION)

!        call convection_implicit_crank_nicolson(uvw, cc, grid, DA, solver, ierr)
!        call forward_euler_convection(grid, cc, uvw, ierr)
!        call forward_euler_MUSCL_convection(grid, cc, uvw, ierr)
         call convection_implicit_backwardeuler(uvw, cc, grid, DA, solver, ierr)

!!         ! AB2
!!         if (iter .eq. 0) then
!!            cc%scminus2 = cc%sc
!!           call convection_backwardeuler_init(grid, cc, uvw, DA, solver, ierr)
!!           call convection_implicit_backwardeuler(uvw, cc, grid, DA, solver, ierr)
!!         !!   call forward_euler_convection(grid, cc, uvw, ierr)
!!            cc%scminus1 = cc%sc
!!            iter = iter + 1
!!         else
!!            call ab2_convection(grid, cc, uvw, ierr)
!!            cc%scminus2 = cc%scminus1
!!            cc%scminus1 = cc%sc
!!         end if

      case (CC_DIFFUSION)

!         do k=grid%kmin_,grid%kmax_
!            do j=grid%jmin_,grid%jmax_
!               do i=grid%imin_,grid%imax_
!
!                  if (cc%mask(i,j,k) .eq. CC_EMPTY) cycle
!
!
!                  ! numerical advection operator
!
!                  cc%DIFF(i,j,k) =  (  cc%lap(-1,3,i,j,k) * cc%sc(i  ,j  ,k-1) &
!                                 +     cc%lap(-1,2,i,j,k) * cc%sc(i  ,j-1,k  ) &
!                                 +     cc%lap(-1,1,i,j,k) * cc%sc(i-1,j  ,k  ) &
!                                 + sum(cc%lap(0,:,i,j,k)) * cc%sc(i  ,j  ,k  ) &
!                                 +     cc%lap(+1,1,i,j,k) * cc%sc(i+1,j  ,k  ) &
!                                 +     cc%lap(+1,2,i,j,k) * cc%sc(i  ,j+1,k  ) &
!                                 +     cc%lap(+1,3,i,j,k) * cc%sc(i  ,j  ,k+1) ) * cc%D
!
!                  x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
!                  if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
!                  x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)
!
!                  V = grid%dx(i) * grid%dy(j) * grid%dz(k)
!                  A = V ** (2.0_WP / 3.0_WP)
!
!                  C = sqrt( (cc%Ax(i+1,j,k) - cc%Ax(i,j,k))**2 &
!                          + (cc%Ay(i,j+1,k) - cc%Ay(i,j,k))**2 &
!                          + (cc%Az(i,j,k+1) - cc%Az(i,j,k))**2 )
!
!                  flx = ( gradient_x(grid, x) * (cc%Ax(i+1,j,k) - cc%Ax(i,j,k))   &
!                        + gradient_y(grid, x) * (cc%Ay(i,j+1,k) - cc%Ay(i,j,k))   &
!                        + gradient_z(grid, x) * (cc%Az(i,j,k+1) - cc%Az(i,j,k)) ) * exp(-time**2) &
!                         / max(epsilon(1.0_WP) * A, C)
!
!                  cc%DIFF(i,j,k) = cc%DIFF(i,j,k) +   cc%Jdiv_bc(i,j,k) * flx
!
!                  cc%DIFF(i,j,k) = cc%DIFF(i,j,k) / cc%V(i,j,k)
!
!                  IB_ASSERT(abs(cc%DIFF(i,j,k)) .gt. 1.0E5, 'explicit', 'CONV blew')
!
!                  x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
!                  if (cc%mask(i,j,k).eq.CC_MIXED) &
!                  x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)
!
!                  ! solution
!
!                  cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)
!
!                  ! volume term
!
!                  cc%rhs(i,j,k) = (- 2.0_WP * time * exp(-time**2) * scalar(grid, x)  &
!                                   - exp(-time**2) * laplacian(grid, x) * cc%D)
!
!               end do
!            end do
!         end do
!
!
!         ! Explicit Scheme
!
!         do k=grid%kmin_,grid%kmax_
!            do j=grid%jmin_,grid%jmax_
!               do i=grid%imin_,grid%imax_
!
!                  if (cc%mask(i, j, k).eq.CC_EMPTY) cycle
!
!                  cc%sc(i,j,k) =  cc%sc(i,j,k)  + dt * cc%DIFF(i,j,k) + dt * cc%rhs(i,j,k)
!
!                  IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E5, 'explicit', 'scalar value blew')
!
!               end do
!            end do
!         end do

         call implicit_crank_nicolson(uvw, cc, grid, DA, solver, ierr)


      end select

      call border_update(grid, cc%sc)

      if (IB_RANK .eq. IB_ROOT) then
         print*, time, dt
      end if

      ierr = 0
      return

   end subroutine explicit

   subroutine forward_euler_convection(grid, cc, uvw, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      implicit none

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw

      integer  :: i, j, k
      real(WP) :: C
      real(WP), dimension(3) :: x

      integer, intent(out) :: ierr


      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i,j,k) .eq. CC_EMPTY) cycle

               ! numerical advection operator

               cc%CONV(i,j,k) =  (  cc%adv(-1,3,i,j,k) * cc%sc(i  ,j  ,k-1) &
                              +     cc%adv(-1,2,i,j,k) * cc%sc(i  ,j-1,k  ) &
                              +     cc%adv(-1,1,i,j,k) * cc%sc(i-1,j  ,k  ) &
                              + sum(cc%adv(0,:,i,j,k)) * cc%sc(i  ,j  ,k  ) &
                              +     cc%adv(+1,1,i,j,k) * cc%sc(i+1,j  ,k  ) &
                              +     cc%adv(+1,2,i,j,k) * cc%sc(i  ,j+1,k  ) &
                              +     cc%adv(+1,3,i,j,k) * cc%sc(i  ,j  ,k+1) )

               x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
               if (cc%mask(i,j,k) .eq. CC_MIXED) then
                  x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                  C = ( uvw%U(i+1,j,k) * cc%Ax(i+1,j,k) - uvw%U(i,j,k) * cc%Ax(i,j,k)   &
                      + uvw%V(i,j+1,k) * cc%Ay(i,j+1,k) - uvw%V(i,j,k) * cc%Ay(i,j,k)   &
                      + uvw%W(i,j,k+1) * cc%Az(i,j,k+1) - uvw%W(i,j,k) * cc%Az(i,j,k) )

                  if (C .gt. 0.0_WP) &
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) -  C * exp(-time**2) * scalar(grid, x)
               end if

               cc%CONV(i,j,k) = cc%CONV(i,j,k)/cc%V(i,j,k)

               IB_ASSERT(abs(cc%CONV(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'CONV blew')

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! solution

               cc%sol(i,j,k) = exp(-time)

               ! volume term

               cc%rhs(i,j,k) = - 2.0_WP * time * exp(-time**2) * scalar(grid, x)      &
                               + exp(-time**2) * ( gradient_x(grid, x)*(uvw%U(i,j,k) + uvw%U(i+1,j,k)) * 0.5_WP   &
                                                 + gradient_y(grid, x)*(uvw%V(i,j,k) + uvw%V(i,j+1,k)) * 0.5_WP &
                                                 + gradient_z(grid, x)*(uvw%W(i,j,k) + uvw%W(i,j,k+1)) * 0.5_WP)

            end do
         end do
      end do


      ! Explicit Scheme

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) cycle

               cc%sc(i,j,k) =  cc%sc(i,j,k)  - dt * cc%sc(i,j,k) !+ dt * cc%rhs(i,j,k)

               IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'scalar value blew')

            end do
         end do
      end do

      ierr = 0
      return

   end subroutine forward_euler_convection

   subroutine implicit_crank_nicolson(uvw, cc, grid, DA, solver, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      use petscing
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "petsc/finclude/petscdmda.h90"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      integer, intent(out) :: ierr

      PetscErrorCode :: perr
      integer :: i, j, k
      MatStencil :: ii, jj, kk

      real(WP) :: V, A, C, flx, tem
      real(WP), dimension(3) :: x

      KSP :: solver
!!!   PC :: prec
      Vec ::  rhs, num, bc, oldscalar

      PetscScalar, dimension(:,:,:), pointer ::  ar2, temp1, temp2

      call DMCreateGlobalVector(DA, rhs, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, num, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, bc, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, oldscalar, perr) ; CHKERRQ(perr)

      ! compute the right-hand side
      call DMDAVecGetArrayF90(DA, bc, temp2, perr) ; CHKERRQ(perr)
      call DMDAVecGetArrayF90(DA, oldscalar, temp1, perr) ; CHKERRQ(perr)

      buf1(1:3) = 0.0_WP

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! old scalar value

               temp1(ii,jj,kk) = real(cc%sc(i,j,k), PP)

               ! source

               tem =  dt * cc%V(i,j,k) * &
                     (- 2.0_WP * time * exp(-time**2) * scalar(grid, x)  &
                      - exp(-time**2) * laplacian(grid, x) * cc%D)

               ! correction
               if (cc%mask(i,j,k) .ne. CC_EMPTY) &
               buf1(1) = buf1(1) + tem/dt

               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  temp1(ii,jj,kk) = 0.0_PP

               else if (cc%mask(i,j,k) .eq. CC_MIXED) then
                  ! boundary terms

                  select case (cc%bc)
                  case (CC_DIRICHLET)

                     ! -z stencil
                     x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k-1) /)
                     if (cc%mask(i  ,j  ,k-1).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j  ,k-1), cc%Yi(i  ,j  ,k-1), cc%Zi(i  ,j  ,k-1)/)

                     tem = tem +   cc%Jdiv_z(0,i,j,k) * cc%grad_z_bc(-1,i,j,k  ) &
                                  * exp(-time**2) * scalar(grid, x) * dt * cc%D

                     ! -y stencil
                     x =     (/grid%xm(i  ),  grid%ym(j-1),  grid%zm(k  ) /)
                     if (cc%mask(i  ,j-1,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j-1,k  ), cc%Yi(i  ,j-1,k  ), cc%Zi(i  ,j-1,k  )/)

                     tem = tem +   cc%Jdiv_y(0,i,j,k) * cc%grad_y_bc(-1,i,j  ,k)  &
                                  * exp(-time**2)* scalar(grid, x) * dt * cc%D

                     ! -x stencil
                     x =     (/grid%xm(i-1),  grid%ym(j  ),  grid%zm(k  ) /)
                     if (cc%mask(i-1,j  ,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i-1,j  ,k  ), cc%Yi(i-1,j  ,k  ), cc%Zi(i-1,j  ,k  )/)

                     tem = tem +   cc%Jdiv_x(0,i,j,k) * cc%grad_x_bc(-1,i  ,j,k)  &
                                  * exp(-time**2) * scalar(grid, x) * dt * cc%D

                     ! center
                     x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
                     if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                     tem = tem + ( cc%Jdiv_x(0,i,j,k) * cc%grad_x_bc( 0,i  ,j,k) &
                                 + cc%Jdiv_x(1,i,j,k) * cc%grad_x_bc(-1,i+1,j,k) &
                                 + cc%Jdiv_y(0,i,j,k) * cc%grad_y_bc( 0,i,j  ,k) &
                                 + cc%Jdiv_y(1,i,j,k) * cc%grad_y_bc(-1,i,j+1,k) &
                                 + cc%Jdiv_z(0,i,j,k) * cc%grad_z_bc( 0,i,j,k  ) &
                                 + cc%Jdiv_z(1,i,j,k) * cc%grad_z_bc(-1,i,j,k+1) )  &
                                  * exp(-time**2) * scalar(grid, x) * dt * cc%D

                     ! +x stencil
                     x =     (/grid%xm(i+1),  grid%ym(j  ),  grid%zm(k  ) /)
                     if (cc%mask(i+1,j  ,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i+1,j  ,k  ), cc%Yi(i+1,j  ,k  ), cc%Zi(i+1,j  ,k  )/)

                     tem = tem +   cc%Jdiv_x(1,i,j,k) * cc%grad_x_bc( 0,i+1,j,k)  &
                                  * exp(-time**2) * scalar(grid, x) * dt * cc%D

                     ! +y stencil
                     x =     (/grid%xm(i  ),  grid%ym(j+1),  grid%zm(k  ) /)
                     if (cc%mask(i  ,j+1,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j+1,k  ), cc%Yi(i  ,j+1,k  ), cc%Zi(i  ,j+1,k  )/)

                     tem = tem +   cc%Jdiv_y(1,i,j,k) * cc%grad_y_bc( 0,i,j+1,k)  &
                                  * exp(-time**2) * scalar(grid, x) * dt * cc%D

                     ! +z stencil
                     x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k+1) /)
                     if (cc%mask(i  ,j  ,k+1).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j  ,k+1), cc%Yi(i  ,j  ,k+1), cc%Zi(i  ,j  ,k+1)/)

                     tem = tem +   cc%Jdiv_z(1,i,j,k) * cc%grad_z_bc( 0,i,j,k+1)  &
                                  *exp(-time**2) * scalar(grid, x) * dt * cc%D

                  case (CC_NEUMANN)

                     x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
                     if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
                     x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                     V = grid%dx(i) * grid%dy(j) * grid%dz(k)
                     A = V ** (2.0_WP / 3.0_WP)

                     C = sqrt( (cc%Ax(i+1,j,k) - cc%Ax(i,j,k))**2 &
                             + (cc%Ay(i,j+1,k) - cc%Ay(i,j,k))**2 &
                             + (cc%Az(i,j,k+1) - cc%Az(i,j,k))**2 )

                     flx = ( gradient_x(grid, x) * (cc%Ax(i+1,j,k) - cc%Ax(i,j,k))   &
                           + gradient_y(grid, x) * (cc%Ay(i,j+1,k) - cc%Ay(i,j,k))   &
                           + gradient_z(grid, x) * (cc%Az(i,j,k+1) - cc%Az(i,j,k)) ) * exp(-time**2) &
                         / max(epsilon(1.0_WP) * A, C)

                     tem = tem +   cc%Jdiv_bc(i,j,k) * flx * dt* cc%D

                     ! for correction
                     if (cc%mask(i,j,k) .ne. CC_EMPTY) then
                     buf1(2) = buf1(2) + cc%Jdiv_bc(i,j,k) * flx
                     buf1(3) = buf1(3) + cc%Jdiv_bc(i,j,k)
                     end if

                  end select

               end if

               temp2(ii,jj,kk) = real(tem, PP)

            end do
         end do
      end do

      if (cc%bc.eq.CC_NEUMANN) then

         call parallel_sum(buf1(1:3), buf2(1:3))
!!!      if (is_root()) &
!!!      print*, buf2(1:3)

         ! This is the correction we need to apply

         cor = - sum(buf2(1:2)) / buf2(3)

         buf1(1) = 0.0_WP

         do k=grid%kmin_,grid%kmax_
            kk = int(k - grid%nover - 1, kind(kk))

            do j=grid%jmin_,grid%jmax_
               jj = int(j - grid%nover - 1, kind(jj))

               do i=grid%imin_,grid%imax_
                  ii = int(i - grid%nover - 1, kind(ii))

                  ! CC_NEUMANN  !!! + or - ????

                  temp2(ii,jj,kk) = temp2(ii,jj,kk) + real(cc%Jdiv_bc(i,j,k) * cor, PP)

                  if (cc%mask(i,j,k).ne.CC_EMPTY) &
                  buf1(1) = buf1(1) + real(temp2(ii,jj,kk), WP)

               end do
            end do
         end do

         call parallel_sum(buf1(1), buf2(1))
!!!      if (is_root()) &
!!!      print*, buf2(1)

      end if

      call DMDAVecRestoreArrayF90(DA, oldscalar, temp1, perr)
      call DMDAVecRestoreArrayF90(DA, bc, temp2, perr)

      call MatMultAdd(cc%PetscIplus, oldscalar, bc, rhs, perr)

      ! solver

      call KSPSolve(solver, rhs, num, perr)

      call DMDAVecGetArrayF90(DA, num, ar2, perr)

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
               if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
               x = x + (/cc%X(i  ,j  ,k  ), cc%Y(i  ,j  ,k  ), cc%Z(i  ,j  ,k  )/)

               ! solution

               cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)

               ! numerical

               cc%sc(i,j,k) = real(ar2(ii,jj,kk), WP)

               IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E10_WP, 'explicit', 'DIFF scalar value blew')

            end do
         end do
      end do

      call VecDestroy( rhs, perr)
      call VecDestroy( bc, perr)
      call VecDestroy( num, perr)
      call VecDestroy( oldscalar, perr)

      if (IB_RANK .eq. IB_ROOT) then
         print*, time, dt
      end if

      ierr = 0

      return
   end subroutine implicit_crank_nicolson

   subroutine error_cal(cc, grid, ierr)
      use fileio
      use flow_types
      use parallel
      implicit none

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      integer :: iunit
      integer, intent(out) :: ierr

      integer :: i, j, k, idx

      real(WP) :: inf_tol
      real(WP) :: val, cor
      real(WP), dimension(0:3, 1:3) :: err
      real(WP), dimension(0:2) :: avg1, avg2
      real(WP), dimension(9) :: buf1, buf2

      if (cc%bc.eq.CC_NEUMANN .and. cc%simulation.eq.CC_DIFFUSION) then

         avg1 = 0.0_WP

         do k=grid%kmin_,grid%kmax_
            do j=grid%jmin_,grid%jmax_
               do i=grid%imin_,grid%imax_
                  if (cc%mask(i,j,k).eq.CC_EMPTY) cycle

                  avg1(0) = avg1(0) + cc%V(i,j,k)
                  avg1(1) = avg1(1) + cc%V(i,j,k) * real(cc%sol(i,j,k), WP) ! analytical
                  avg1(2) = avg1(2) + cc%V(i,j,k) * real(cc%sc(i,j,k), WP) ! numerical

               end do
            end do
         end do

         call parallel_sum(avg1, avg2)

!!!      if (is_root())             &
!!!      print*, avg2(1) / avg2(0), &
!!!              avg2(2) / avg2(0)

         cor = (avg2(1) - avg2(2)) / avg2(0)

         avg1 = 0.0_WP

         do k=grid%kmin_,grid%kmax_
            do j=grid%jmin_,grid%jmax_
               do i=grid%imin_,grid%imax_
                  if (cc%mask(i,j,k).eq.CC_EMPTY) cycle

                  cc%sc(i,j,k) = cc%sc(i,j,k) + real(cor, WP)

                  avg1(0) = avg1(0) + cc%V(i,j,k)
                  avg1(1) = avg1(1) + cc%V(i,j,k) * real(cc%sol(i,j,k), WP) ! analytical
                  avg1(2) = avg1(2) + cc%V(i,j,k) * real(cc%sc(i,j,k), WP) ! numerical

               end do
            end do
         end do

         call parallel_sum(avg1, avg2)

!!!      if (is_root())             &
!!!      print*, avg2(1) / avg2(0), &
!!!              avg2(2) / avg2(0)

      end if

      ! ERROR COMPUTATION

      ! For a reason I don't quite understand yet, the Infinity
      !    norm for mixed cells diverges in the case of Neumann
      !    boundary conditions.
      !
      ! For now, I decided to condition the Infinity norm for
      !    cutcells in the Neumann case to "large" cutcells
      !    (say, 1% volume fraction).

      if (cc%bc.eq.CC_DIRICHLET .or. cc%simulation.eq.CC_UPWIND_ADVECTION &
            .or. cc%simulation.eq.CC_CENTERED_ADVECTION &
            .or. cc%simulation.eq.CC_LAX_ADVECTION ) then
        inf_tol = 0.0_WP
      else
         inf_tol = 1.0E-2_WP
         if (IB_RANK .eq. IB_ROOT) &
         write(*, '(a39,a6,es12.5,a7)') 'Inf norm on mixed cells displayed when ', &
                                        'vof > ', inf_tol * 100.0_WP, '% only.'
      end if

      err = 0.0_WP

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_
               if (cc%mask(i,j,k).eq.CC_EMPTY) cycle

               val = real(abs(cc%sol(i,j,k)-cc%sc(i,j,k)), WP)

               idx = mask_to_idx(cc%mask(i-1:i+1,j-1:j+1,k-1:k+1))

               err(0,idx) =     err(0,idx) + cc%V(i,j,k)
               err(1,idx) =     err(1,idx) + cc%V(i,j,k) * val
               err(2,idx) =     err(2,idx) + cc%V(i,j,k) * val ** 2
               if (cc%V(i,j,k).gt.inf_tol*grid%dx(i)*grid%dy(j)*grid%dz(k)) &
               err(3,idx) = max(err(3,idx),                val)

            end do
         end do
      end do

      ! sum over processes

      k = 0
      do j=1,3 ! Type of cell
         do i=0,2 ! Type of error (L0, L1 and L2)
            k = k + 1
            buf1(k) = err(i,j)
         end do
      end do

      call parallel_sum(buf1, buf2)

      k = 0
      do j=1,3
         do i=0,2
            k = k + 1
            err(i,j) = buf2(k)
         end do
      end do

      k = 0
      do j=1,3 ! Type of cell
         do i=3,3 ! Type of error (L infinity)
            k = k + 1
            buf1(k) = err(i,j)
         end do
      end do

      call parallel_max(buf1(1:3), buf2(1:3))

      k = 0
      do j=1,3
         do i=3,3
            k = k + 1
            err(i,j) = buf2(k)
         end do
      end do

      ! normalize

      do j=1,3
         err(1,j) =      err(1,j) / err(0,j)
         err(2,j) = sqrt(err(2,j) / err(0,j))
      end do

      ! report

      if (IB_RANK.eq.IB_ROOT) then
         iunit = iopen()
         open(iunit, file='results.txt', form='formatted', iostat=ierr, access='APPEND')

!         write(*, '(a16)') 'ERRORS ON SCALAR'
!         write(*, '(a17,3a14)') '                 ', &
!                                '      L1      ',    &
!                                '      L2      ',    &
!                                '     Linf     '
         do j=1,3
            if (j.eq.1) &
            write(iunit, '(a17,i4,3es14.5)') 'Full cells       ', grid%nx, err(1,j), err(2,j), err(3,j)
            if (j.eq.2) &
            write(iunit, '(a17,i4,3es14.5)') 'Near cells       ', grid%nx, err(1,j), err(2,j), err(3,j)
            if (j.eq.3) &
            write(iunit, '(a17,i4,3es14.5)') 'Boundary cells   ', grid%nx, err(1,j), err(2,j), err(3,j)
         end do

         close(iclose(iunit))
      end if

      ierr = 0

      IB_GLOBAL_LVERBOSE('scalar_mms', 'done.')

      return
   end subroutine error_cal

   subroutine diffusion_crank_init(grid, cc, uvw, DA, solver, ierr)
      use timing
      use time_info
      use cfling
      use parallel
      use petscing
      use flow_types
      use velocity
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "slepc/finclude/slepcsys.h"
#include "slepc/finclude/slepceps.h"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      PC :: prec
      PCType :: pctype
      KSP :: solver
      integer, intent(out) :: ierr

      integer :: i, j, k, l

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      PetscErrorCode :: perr
      MatStencil :: ii, jj, kk
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscBool :: is_sym
      PetscReal :: tol

      associate(imin_ => grid%imin_, jmin_ => grid%jmin_, kmin_ => grid%kmin_, &
                imax_ => grid%imax_, jmax_ => grid%jmax_, kmax_ => grid%kmax_, &
                imino_ => grid%imino_, jmino_ => grid%jmino_, kmino_ => grid%kmino_, &
                imaxo_ => grid%imaxo_, jmaxo_ => grid%jmaxo_, kmaxo_ => grid%kmaxo_, &
                nover => grid%nover )

      call scalar_metric_init(uvw, cc, grid, DA, ierr)

      ! I + dt/2.0

      do k=kmin_,kmax_
         kk = int(k - nover - 1, kind(kk))

         do j=jmin_,jmax_
            jj = int(j - nover - 1, kind(jj))

            do i=imin_,imax_
               ii = int(i - nover - 1, kind(ii))

               row(MatStencil_i) = ii
               row(MatStencil_j) = jj
               row(MatStencil_k) = kk

               l = 1
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,3,i,j,k), PP)
               else
                  val(l) = real(  dt * 0.5_WP *  cc%lap(-1,3,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk - 1

               l = 2
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,2,i,j,k), PP)
               else
                  val(l) = real(  dt * 0.5_WP *  cc%lap(-1,2,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj - 1
               col(MatStencil_k, l) = kk

               l = 3
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,1,i,j,k) ,PP)
               else
                  val(l) = real(  dt * 0.5_WP *  cc%lap(-1,1,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii - 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 4
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( 1.0_WP, PP)
               else
                  val(l) = real( cc%V(i,j,k) + dt * 0.5_WP * sum(cc%lap( 0,:,i,j,k)) * cc%D, PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 5
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%lap(+1,1,i,j,k), PP)
               else
                  val(l) = real( dt * 0.5_WP *  cc%lap(+1,1,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii + 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 6
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%lap(+1,2,i,j,k), PP)
               else
                  val(l) = real( dt * 0.5_WP *   cc%lap(+1,2,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj + 1
               col(MatStencil_k, l) = kk

               l = 7
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(+1,3,i,j,k), PP)
               else
                  val(l) = real( dt * 0.5_WP *   cc%lap(+1,3,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk + 1

               call MatSetValuesStencil(cc%PetscIplus, ONE, row, SEVEN, col, val, INSERT_VALUES, perr)
            end do
         end do
      end do

      call MatAssemblyBegin(cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)
      call MatAssemblyEnd  (cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)

      ! I - dt/2.0

      do k=kmin_,kmax_
         kk = int(k - nover - 1, kind(kk))

         do j=jmin_,jmax_
            jj = int(j - nover - 1, kind(jj))

            do i=imin_,imax_
               ii = int(i - nover - 1, kind(ii))

               row(MatStencil_i) = ii
               row(MatStencil_j) = jj
               row(MatStencil_k) = kk

               l = 1
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,3,i,j,k), PP)
               else
                  val(l) = real(  -dt * 0.5_WP *  cc%lap(-1,3,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk - 1

               l = 2
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,2,i,j,k), PP)
               else
                  val(l) = real(  -dt * 0.5_WP *  cc%lap(-1,2,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj - 1
               col(MatStencil_k, l) = kk

               l = 3
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(-1,1,i,j,k) ,PP)
               else
                  val(l) = real(  -dt * 0.5_WP *  cc%lap(-1,1,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii - 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 4
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( 1.0_WP, PP)
               else
                  val(l) = real( cc%V(i,j,k) - dt * 0.5_WP * sum(cc%lap( 0,:,i,j,k)) * cc%D, PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 5
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%lap(+1,1,i,j,k), PP)
               else
                  val(l) = real( -dt * 0.5_WP *  cc%lap(+1,1,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii + 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 6
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%lap(+1,2,i,j,k), PP)
               else
                  val(l) = real( -dt * 0.5_WP *   cc%lap(+1,2,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj + 1
               col(MatStencil_k, l) = kk

               l = 7
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%lap(+1,3,i,j,k), PP)
               else
                  val(l) = real( -dt * 0.5_WP *   cc%lap(+1,3,i,j,k) * cc%D,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk + 1

               call MatSetValuesStencil(cc%PetscIminus, ONE, row, SEVEN, col, val, INSERT_VALUES, perr)
            end do
         end do
      end do

      call MatAssemblyBegin(cc%PetscIminus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)
      call MatAssemblyEnd  (cc%PetscIminus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)


!      tol = real(grid%dx(imin_)*grid%dy(jmin_)*grid%dz(kmin_), PP)
!      tol = epsilon(1.0_PP) * tol ** (1.0_PP / 3.0_PP)
!
!      if (grid%cart%nproc .eq. 1) then
!         call MatIsSymmetric(cc%PetscIminus, tol, is_sym, perr)
!         if (is_sym) then
!            write(*, '(a23)'), '--- Matrix is symmetric'
!         else
!            write(*, '(a27)'), '*** Matrix IS NOT SYMMETRIC'
!         end if
!      else
!         IB_GLOBAL_LVERBOSE('scalar_metric_init', 'Symmetry test in serial only')
!      end if



      call KSPCreate(PETSC_COMM_WORLD, solver, perr) ; CHKERRQ(perr)

      call KSPSetType(solver, KSPSYMMLQ, perr);CHKERRQ(ierr)
      call KSPCGSetType(solver, 0, perr); CHKERRQ(ierr)
      call KSPGetPC(solver, prec, perr);CHKERRQ(ierr)
      call PCSetType(prec ,PCJACOBI, perr);CHKERRQ(ierr)

!!!      call PCMGSetLevels(prec ,1 , PETSC_NULL_OBJECT, perr);
!!!      call PCMGSetType(prec, PC_MG_FULL, perr);
!!!      call PCMGSetGalerkin(prec,PETSC_TRUE,perr);

      call KSPSetFromOptions(solver, perr);CHKERRQ(ierr)

      call KSPSetOperators(solver, cc%PetscIminus, cc%PetscIminus, perr) ; CHKERRQ(perr)


      end associate

      ierr = 0

      IB_GLOBAL_LVERBOSE('diffusion crank_init', 'done.')
      return
   end subroutine diffusion_crank_init

   subroutine convection_crank_init(grid, cc, uvw, DA, solver, ierr)
      use timing
      use time_info
      use cfling
      use parallel
      use petscing
      use flow_types
      use velocity
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "slepc/finclude/slepcsys.h"
#include "slepc/finclude/slepceps.h"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      PC :: prec
      PCType :: pctype
      KSP :: solver
      integer, intent(out) :: ierr

      integer :: i, j, k, l

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      PetscErrorCode :: perr
      MatStencil :: ii, jj, kk
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscBool :: is_sym
      PetscReal :: tol

      associate(imin_ => grid%imin_, jmin_ => grid%jmin_, kmin_ => grid%kmin_, &
                imax_ => grid%imax_, jmax_ => grid%jmax_, kmax_ => grid%kmax_, &
                imino_ => grid%imino_, jmino_ => grid%jmino_, kmino_ => grid%kmino_, &
                imaxo_ => grid%imaxo_, jmaxo_ => grid%jmaxo_, kmaxo_ => grid%kmaxo_, &
                nover => grid%nover )

      ! I + dt/2.0

      do k=kmin_,kmax_
         kk = int(k - nover - 1, kind(kk))

         do j=jmin_,jmax_
            jj = int(j - nover - 1, kind(jj))

            do i=imin_,imax_
               ii = int(i - nover - 1, kind(ii))

               row(MatStencil_i) = ii
               row(MatStencil_j) = jj
               row(MatStencil_k) = kk

               l = 1
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,3,i,j,k), PP)
               else
                  !val(l) = real(  dt * 0.5_WP *  cc%adv(-1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk - 1

               l = 2
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,2,i,j,k), PP)
               else
                  !val(l) = real(  dt * 0.5_WP *  cc%adv(-1,2,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj - 1
               col(MatStencil_k, l) = kk

               l = 3
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,1,i,j,k) ,PP)
               else
                  !val(l) = real(  dt * 0.5_WP *  cc%adv(-1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii - 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 4
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( 1.0_WP, PP)
               else
                  !val(l) =  real( cc%V(i,j,k) + dt * 0.5_WP * sum(cc%adv( 0,:,i,j,k)),  PP)
                  val(l) =  real( 1.0_WP + dt * 0.5_WP ,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 5
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,1,i,j,k), PP)
               else
                  !val(l) = real( dt * 0.5_WP *  cc%adv(+1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii + 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 6
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,2,i,j,k), PP)
               else
                  !val(l) = real( dt * 0.5_WP *   cc%adv(+1,2,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj + 1
               col(MatStencil_k, l) = kk

               l = 7
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(+1,3,i,j,k), PP)
               else
                  !val(l) = real( dt * 0.5_WP *   cc%adv(+1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk + 1

               call MatSetValuesStencil(cc%PetscIplus, ONE, row, SEVEN, col, val, INSERT_VALUES, perr)
            end do
         end do
      end do

      call MatAssemblyBegin(cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)
      call MatAssemblyEnd  (cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)

      ! I - dt/2.0

      do k=kmin_,kmax_
         kk = int(k - nover - 1, kind(kk))

         do j=jmin_,jmax_
            jj = int(j - nover - 1, kind(jj))

            do i=imin_,imax_
               ii = int(i - nover - 1, kind(ii))

               row(MatStencil_i) = ii
               row(MatStencil_j) = jj
               row(MatStencil_k) = kk

               l = 1
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,3,i,j,k), PP)
               else
                  !val(l) = real(  -dt * 0.5_WP *  cc%adv(-1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk - 1

               l = 2
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,2,i,j,k), PP)
               else
                  !val(l) = real(  -dt * 0.5_WP *  cc%adv(-1,2,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj - 1
               col(MatStencil_k, l) = kk

               l = 3
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,1,i,j,k) ,PP)
               else
                  !val(l) = real(  -dt * 0.5_WP *  cc%adv(-1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii - 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 4
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( 1.0_WP, PP)
               else
                  !val(l) = real( cc%V(i,j,k) - dt * 0.5_WP * sum(cc%adv( 0,:,i,j,k)), PP)
                  val(l) = real( 1.0_WP - dt * 0.5_WP , PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 5
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,1,i,j,k), PP)
               else
                  !val(l) = real( -dt * 0.5_WP *  cc%adv(+1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii + 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 6
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,2,i,j,k), PP)
               else
                  !val(l) = real( -dt * 0.5_WP *   cc%adv(+1,2,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj + 1
               col(MatStencil_k, l) = kk

               l = 7
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(+1,3,i,j,k), PP)
               else
                  !val(l) = real( -dt * 0.5_WP *   cc%adv(+1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk + 1

               call MatSetValuesStencil(cc%PetscIminus, ONE, row, SEVEN, col, val, INSERT_VALUES, perr)
            end do
         end do
      end do

      call MatAssemblyBegin(cc%PetscIminus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)
      call MatAssemblyEnd  (cc%PetscIminus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solver, perr) ; CHKERRQ(perr)

      call KSPSetFromOptions(solver, perr);CHKERRQ(ierr)

      call KSPSetOperators(solver, cc%PetscIplus, cc%PetscIplus, perr) ; CHKERRQ(perr)

      end associate

      ierr = 0

      IB_GLOBAL_LVERBOSE('convection_crank_init', 'done.')
      return
   end subroutine convection_crank_init

   subroutine convection_implicit_crank_nicolson(uvw, cc, grid, DA, solver, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      use petscing
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "petsc/finclude/petscdmda.h90"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      integer, intent(out) :: ierr

      PetscErrorCode :: perr
      integer :: i, j, k
      MatStencil :: ii, jj, kk

      real(WP) :: V, A, C, flx, tem
      real(WP), dimension(3) :: x

      KSP :: solver
!!!   PC :: prec
      MatNullSpace :: nullsp
      Vec ::  rhs, num, bc, oldscalar

      PetscScalar, dimension(:,:,:), pointer ::  ar2, temp1, temp2

      call DMCreateGlobalVector(DA, rhs, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, num, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, bc, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, oldscalar, perr) ; CHKERRQ(perr)

      ! compute the right-hand side
      call DMDAVecGetArrayF90(DA, bc, temp2, perr) ; CHKERRQ(perr)
      call DMDAVecGetArrayF90(DA, oldscalar, temp1, perr) ; CHKERRQ(perr)


      call convection_crank_init(grid, cc, uvw, DA, solver, ierr)

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! old scalar value

               temp1(ii,jj,kk) = real(cc%sc(i,j,k), PP)

               ! source

!!               tem = dt * cc%V(i,j,K) * ( - 2.0_WP * time * exp(-time**2) * scalar(grid, x) &
!!                     + exp(-time**2)  * ( gradient_x(grid, x)*(uvw%U(i,j,k) + uvw%U(i+1,j,k)) * 0.5_WP &
!!                                        + gradient_y(grid, x)*(uvw%V(i,j,k) + uvw%V(i,j+1,k)) * 0.5_WP &
!!                                        + gradient_z(grid, x)*(uvw%W(i,j,k) + uvw%W(i,j,k+1)) * 0.5_WP) )
               tem = 0.0_PP

               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  temp1(ii,jj,kk) = 0.0_PP

               else if (cc%mask(i,j,k) .eq. CC_MIXED) then

                  ! boundary terms
                  x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
                  if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
                  x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                  C = ( uvw%U(i+1,j,k) * cc%Ax(i+1,j,k) - uvw%U(i,j,k) * cc%Ax(i,j,k)   &
                      + uvw%V(i,j+1,k) * cc%Ay(i,j+1,k) - uvw%V(i,j,k) * cc%Ay(i,j,k)   &
                      + uvw%W(i,j,k+1) * cc%Az(i,j,k+1) - uvw%W(i,j,k) * cc%Az(i,j,k) )

                  if (C .gt. 0.0_WP) &
                  tem = tem +  C * exp(-time**2) * scalar(grid, x) * dt

               end if

               temp2(ii,jj,kk) = real(tem, PP)

            end do
         end do
      end do


      call DMDAVecRestoreArrayF90(DA, oldscalar, temp1, perr)
      call DMDAVecRestoreArrayF90(DA, bc, temp2, perr)

      call MatMultAdd(cc%PetscIminus, oldscalar, bc, rhs, perr)

!!!   ! null space create (does nothing yet, need to investigate)
!!!
!!!   call MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_FALSE, 0, 1, nullsp, perr)
!!!   call MatNullSpaceRemove(nullsp, rhs, perr)
!!!   call MatNullSpaceDestroy(nullsp, perr)

      ! solver

      call KSPSolve(solver, rhs, num, perr)

      call DMDAVecGetArrayF90(DA, num, ar2, perr)

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
               if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
               x = x + (/cc%X(i  ,j  ,k  ), cc%Y(i  ,j  ,k  ), cc%Z(i  ,j  ,k  )/)

               ! solution

!!               cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)
               cc%sol(i,j,k) = exp(-time)

               ! numerical

               cc%sc(i,j,k) = real(ar2(ii,jj,kk), WP)

               IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'CONV scalar value blew')

            end do
         end do
      end do

      call VecDestroy( rhs, perr)
      call VecDestroy( bc, perr)
      call VecDestroy( num, perr)
      call VecDestroy( oldscalar, perr)

      ierr = 0

      return
   end subroutine convection_implicit_crank_nicolson

   subroutine convection_backwardeuler_init(grid, cc, uvw, DA, solver, ierr)
      use timing
      use time_info
      use cfling
      use parallel
      use petscing
      use flow_types
      use velocity
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "slepc/finclude/slepcsys.h"
#include "slepc/finclude/slepceps.h"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      PC :: prec
      PCType :: pctype
      KSP :: solver
      integer, intent(out) :: ierr

      integer :: i, j, k, l

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      PetscErrorCode :: perr
      MatStencil :: ii, jj, kk
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscBool :: is_sym
      PetscReal :: tol

      associate(imin_ => grid%imin_, jmin_ => grid%jmin_, kmin_ => grid%kmin_, &
                imax_ => grid%imax_, jmax_ => grid%jmax_, kmax_ => grid%kmax_, &
                imino_ => grid%imino_, jmino_ => grid%jmino_, kmino_ => grid%kmino_, &
                imaxo_ => grid%imaxo_, jmaxo_ => grid%jmaxo_, kmaxo_ => grid%kmaxo_, &
                nover => grid%nover )

      call scalar_metric_init(uvw, cc, grid, DA, ierr)

      ! I + dt

      do k=kmin_,kmax_
         kk = int(k - nover - 1, kind(kk))

         do j=jmin_,jmax_
            jj = int(j - nover - 1, kind(jj))

            do i=imin_,imax_
               ii = int(i - nover - 1, kind(ii))

               row(MatStencil_i) = ii
               row(MatStencil_j) = jj
               row(MatStencil_k) = kk

               l = 1
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,3,i,j,k), PP)
               else
                  !val(l) = real(  dt *  cc%adv(-1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk - 1

               l = 2
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,2,i,j,k), PP)
               else
                  !val(l) = real(  dt *  cc%adv(-1,2,i,j,k),  PP)
                  val(l) =0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj - 1
               col(MatStencil_k, l) = kk

               l = 3
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(-1,1,i,j,k) ,PP)
               else
                  !val(l) = real(  dt *  cc%adv(-1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii - 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 4
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( 1.0_WP, PP)
               else
                  !val(l) = real( cc%V(i,j,k) + dt * sum(cc%adv( 0,:,i,j,k)),  PP)
                  val(l) = real( 1.0_WP + dt ,  PP)
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 5
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,1,i,j,k), PP)
               else
                  !val(l) = real( dt *  cc%adv(+1,1,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii + 1
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk

               l = 6
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real(cc%adv(+1,2,i,j,k), PP)
               else
                  !val(l) = real( dt * cc%adv(+1,2,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj + 1
               col(MatStencil_k, l) = kk

               l = 7
               if (cc%mask(i,j,k) .eq. CC_EMPTY) then
                  val(l) = real( cc%adv(+1,3,i,j,k), PP)
               else
                  !val(l) = real( dt * cc%adv(+1,3,i,j,k),  PP)
                  val(l) = 0.0_PP
               end if
               col(MatStencil_i, l) = ii
               col(MatStencil_j, l) = jj
               col(MatStencil_k, l) = kk + 1

               call MatSetValuesStencil(cc%PetscIplus, ONE, row, SEVEN, col, val, INSERT_VALUES, perr)
            end do
         end do
      end do

      call MatAssemblyBegin(cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)
      call MatAssemblyEnd  (cc%PetscIplus, MAT_FINAL_ASSEMBLY, perr) ; CHKERRQ(perr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solver, perr) ; CHKERRQ(perr)

      call KSPSetFromOptions(solver, perr);CHKERRQ(ierr)

      call KSPSetOperators(solver, cc%PetscIplus, cc%PetscIplus, perr) ; CHKERRQ(perr)

      end associate

      ierr = 0

      IB_GLOBAL_LVERBOSE('convection_backwardeuler_init', 'done.')
      return

   end subroutine convection_backwardeuler_init

   subroutine convection_implicit_backwardeuler(uvw, cc, grid, DA, solver, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      use petscing
      implicit none
#include "petsc/finclude/petscsys.h"
#include "petsc/finclude/petscvec.h"
#include "petsc/finclude/petscdmdef.h"
#include "petsc/finclude/petscdmda.h90"

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw
      DM :: DA
      integer, intent(out) :: ierr

      PetscErrorCode :: perr
      integer :: i, j, k
      MatStencil :: ii, jj, kk

      real(WP) :: V, A, C, flx, tem
      real(WP), dimension(3) :: x

      KSP :: solver
!!!   PC :: prec
      Vec ::  rhs, num

      PetscScalar, dimension(:,:,:), pointer ::  ar2, temp1, temp2

      call convection_backwardeuler_init(grid, cc, uvw, DA, solver, ierr)

      call DMCreateGlobalVector(DA, rhs, perr) ; CHKERRQ(perr)
      call DMCreateGlobalVector(DA, num, perr) ; CHKERRQ(perr)

      ! compute the right-hand side
      call DMDAVecGetArrayF90(DA, rhs, temp2, perr) ; CHKERRQ(perr)

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! old scalar value

!               temp2(ii,jj,kk) = cc%sc(i,j,k)

               ! source

               temp2(ii,jj,kk) =  cc%sc(i,j,k)
               !!temp2(ii,jj,kk) = cc%V(i,j,k) * cc%sc(i,j,k) + &
                                 !!dt * cc%V(i,j,K) * ( - 2.0_WP * time * exp(-time**2) * scalar(grid, x) &
                                 !!+ exp(-time**2)  * ( gradient_x(grid, x)*(uvw%U(i,j,k) + uvw%U(i+1,j,k)) * 0.5_WP &
                                 !!                   + gradient_y(grid, x)*(uvw%V(i,j,k) + uvw%V(i,j+1,k)) * 0.5_WP &
                                 !!                   + gradient_z(grid, x)*(uvw%W(i,j,k) + uvw%W(i,j,k+1)) * 0.5_WP) )

               if (cc%mask(i,j,k) .eq. CC_MIXED) then

                  ! boundary terms
                  x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
                  if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
                  x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                  C = ( uvw%U(i+1,j,k) * cc%Ax(i+1,j,k) - uvw%U(i,j,k) * cc%Ax(i,j,k)   &
                      + uvw%V(i,j+1,k) * cc%Ay(i,j+1,k) - uvw%V(i,j,k) * cc%Ay(i,j,k)   &
                      + uvw%W(i,j,k+1) * cc%Az(i,j,k+1) - uvw%W(i,j,k) * cc%Az(i,j,k) )

                  if (C .gt. 0.0_WP) &
                  temp2(ii,jj,kk) = temp2(ii,jj,kk) +  C * exp(-time**2) * scalar(grid, x) * dt

               end if

               temp2(ii,jj,kk) = real(temp2(ii,jj,kk), PP)

            end do
         end do
      end do


      call DMDAVecRestoreArrayF90(DA, rhs, temp2, perr)

      ! solver

      call KSPSolve(solver, rhs, num, perr)

      call DMDAVecGetArrayF90(DA, num, ar2, perr)

      do k=grid%kmin_,grid%kmax_
         kk = int(k - grid%nover - 1, kind(kk))

         do j=grid%jmin_,grid%jmax_
            jj = int(j - grid%nover - 1, kind(jj))

            do i=grid%imin_,grid%imax_
               ii = int(i - grid%nover - 1, kind(ii))

               x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
               if (cc%mask(i  ,j  ,k  ).eq.CC_MIXED) &
               x = x + (/cc%X(i  ,j  ,k  ), cc%Y(i  ,j  ,k  ), cc%Z(i  ,j  ,k  )/)

               ! solution

               !cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)
               cc%sol(i,j,k) = exp(-time)

               ! numerical

               cc%sc(i,j,k) = real(ar2(ii,jj,kk), WP)

               IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'CONV scalar value blew')

            end do
         end do
      end do

      call VecDestroy( rhs, perr)
      call VecDestroy( num, perr)

      ierr = 0

      return
   end subroutine convection_implicit_backwardeuler

   ! only works for FULL CELLS (no shapes)
   ! only works for CC_UPWIND_ADVECTION
   ! I actually don't know what happens with shapes input
   subroutine forward_euler_MUSCL_convection(grid, cc, uvw, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      implicit none

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw

      integer  :: i, j, k
      real(WP) :: C
      real(WP), dimension(3) :: x

      integer, intent(out) :: ierr

      ! types of slope limiters

      call mclimiter(grid, cc, ierr)
!     call minmod_slope(grid, cc, ierr)
!     call superbee(grid, cc, ierr)


      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i,j,k) .eq. CC_EMPTY) cycle

               ! numerical advection operator

               cc%CONV(i,j,k) =  (  cc%adv(-1,3,i,j,k) * cc%sc(i  ,j  ,k-1) &
                              +     cc%adv(-1,2,i,j,k) * cc%sc(i  ,j-1,k  ) &
                              +     cc%adv(-1,1,i,j,k) * cc%sc(i-1,j  ,k  ) &
                              + sum(cc%adv(0,:,i,j,k)) * cc%sc(i  ,j  ,k  ) &
                              +     cc%adv(+1,1,i,j,k) * cc%sc(i+1,j  ,k  ) &
                              +     cc%adv(+1,2,i,j,k) * cc%sc(i  ,j+1,k  ) &
                              +     cc%adv(+1,3,i,j,k) * cc%sc(i  ,j  ,k+1) )

               x =     (/grid%xm(i  ),  grid%ym(j  ),  grid%zm(k  ) /)
               if (cc%mask(i,j,k) .eq. CC_MIXED) then
                  x = x + (/cc%Xi(i  ,j  ,k  ), cc%Yi(i  ,j  ,k  ), cc%Zi(i  ,j  ,k  )/)

                  C = ( uvw%U(i+1,j,k) * cc%Ax(i+1,j,k) - uvw%U(i,j,k) * cc%Ax(i,j,k)   &
                      + uvw%V(i,j+1,k) * cc%Ay(i,j+1,k) - uvw%V(i,j,k) * cc%Ay(i,j,k)   &
                      + uvw%W(i,j,k+1) * cc%Az(i,j,k+1) - uvw%W(i,j,k) * cc%Az(i,j,k) )

                  if (C .gt. 0.0_WP) &
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) -  C * exp(-time**2) * scalar(grid, x)
               end if

               ! MUSCL stuff
               ! x direction
               if (uvw%U(i,j,k) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_x(0,i,j,k) * uvw%U(i,j,k) * &
                                  (grid%dx(i) - uvw%U(i,j,k)*dt)*(cc%sigma_x(i-1,j,k))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_x(0,i,j,k) * uvw%U(i,j,k) * &
                                  (grid%dx(i) + uvw%U(i,j,k)*dt)*cc%sigma_x(i,j,k)
               end if

               if (uvw%U(i+1,j,k) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_x(1,i,j,k) * uvw%U(i+1,j,k) * &
                                  (grid%dx(i) - uvw%U(i+1,j,k)*dt)*(cc%sigma_x(i,j,k))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_x(1,i,j,k) * uvw%U(i+1,j,k) * &
                                  (grid%dx(i) + uvw%U(i+1,j,k)*dt)*cc%sigma_x(i+1,j,k)
               end if

               ! y direction

               if (uvw%V(i,j,k) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_y(0,i,j,k) * uvw%V(i,j,k) * &
                                  (grid%dy(j) - uvw%V(i,j,k)*dt)*(cc%sigma_y(i,j-1,k))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_y(0,i,j,k) * uvw%V(i,j,k) * &
                                  (grid%dy(j) + uvw%V(i,j,k)*dt)*cc%sigma_y(i,j,k)
               end if

               if (uvw%V(i,j+1,k) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_y(1,i,j,k) * uvw%V(i,j+1,k) * &
                                  (grid%dy(j) - uvw%V(i,j+1,k)*dt)*(cc%sigma_y(i,j,k))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_y(1,i,j,k) * uvw%V(i,j+1,k) * &
                                  (grid%dy(j) + uvw%V(i,j+1,k)*dt)*cc%sigma_y(i,j+1,k)
               end if

               ! z direction

               if (uvw%W(i,j,k) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_z(0,i,j,k) * uvw%W(i,j,k) * &
                                  (grid%dz(k) - uvw%W(i,j,k)*dt)*(cc%sigma_z(i,j,k-1))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_z(0,i,j,k) * uvw%W(i,j,k) * &
                                  (grid%dz(k) + uvw%W(i,j,k)*dt)*cc%sigma_z(i,j,k)
               end if

               if (uvw%W(i,j,k+1) .ge. 0.0_WP) then
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) + 0.5_WP * cc%Jdiv_z(1,i,j,k) * uvw%W(i,j,k+1) * &
                                  (grid%dz(k) - uvw%W(i,j,k+1)*dt)*(cc%sigma_z(i,j,k))
               else
                  cc%CONV(i,j,k) = cc%CONV(i,j,k) - 0.5_WP * cc%Jdiv_z(1,i,j,k) * uvw%W(i,j,k+1) * &
                                  (grid%dz(k) + uvw%W(i,j,k+1)*dt)*cc%sigma_z(i,j,k+1)
               end if


               cc%CONV(i,j,k) = cc%CONV(i,j,k)/cc%V(i,j,k)

               IB_ASSERT(abs(cc%CONV(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'CONV blew')

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! solution

               cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)

               ! volume term

               cc%rhs(i,j,k) = - 2.0_WP * time * exp(-time**2) * scalar(grid, x)      &
                               + exp(-time**2) * ( gradient_x(grid, x)*(uvw%U(i,j,k) + uvw%U(i+1,j,k)) * 0.5_WP   &
                                                 + gradient_y(grid, x)*(uvw%V(i,j,k) + uvw%V(i,j+1,k)) * 0.5_WP &
                                                 + gradient_z(grid, x)*(uvw%W(i,j,k) + uvw%W(i,j,k+1)) * 0.5_WP)

            end do
         end do
      end do


      ! Explicit Scheme

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) cycle

               cc%sc(i,j,k) =  cc%sc(i,j,k)  - dt * cc%CONV(i,j,k) + dt * cc%rhs(i,j,k)

               IB_ASSERT(abs(cc%sc(i,j,k)) .gt. 1.0E5_WP, 'explicit', 'scalar value blew')

            end do
         end do
      end do

      ierr = 0
      return

   end subroutine forward_euler_MUSCL_convection

   ! only for full cells
   subroutine ab2_convection(grid, cc, uvw, ierr)
      use fileio
      use time_info
      use timing
      use cfling
      use flow_types
      implicit none

      type(cutcell_t) :: cc
      type(grid_t) :: grid
      type(uvw_t) :: uvw

      integer  :: i, j, k
      real(WP) :: C
      real(WP), dimension(3) :: x

      integer, intent(out) :: ierr

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i,j,k) .eq. CC_EMPTY) cycle

               ! numerical advection operator

               cc%CONV(i,j,k) =  (  cc%adv(-1,3,i,j,k) * cc%scminus1(i  ,j  ,k-1) &
                              +     cc%adv(-1,2,i,j,k) * cc%scminus1(i  ,j-1,k  ) &
                              +     cc%adv(-1,1,i,j,k) * cc%scminus1(i-1,j  ,k  ) &
                              + sum(cc%adv(0,:,i,j,k)) * cc%scminus1(i  ,j  ,k  ) &
                              +     cc%adv(+1,1,i,j,k) * cc%scminus1(i+1,j  ,k  ) &
                              +     cc%adv(+1,2,i,j,k) * cc%scminus1(i  ,j+1,k  ) &
                              +     cc%adv(+1,3,i,j,k) * cc%scminus1(i  ,j  ,k+1) )


               cc%CONVminus(i,j,k) =  (  cc%adv(-1,3,i,j,k) * cc%scminus2(i  ,j  ,k-1) &
                                   +     cc%adv(-1,2,i,j,k) * cc%scminus2(i  ,j-1,k  ) &
                                   +     cc%adv(-1,1,i,j,k) * cc%scminus2(i-1,j  ,k  ) &
                                   + sum(cc%adv(0,:,i,j,k)) * cc%scminus2(i  ,j  ,k  ) &
                                   +     cc%adv(+1,1,i,j,k) * cc%scminus2(i+1,j  ,k  ) &
                                   +     cc%adv(+1,2,i,j,k) * cc%scminus2(i  ,j+1,k  ) &
                                   +     cc%adv(+1,3,i,j,k) * cc%scminus2(i  ,j  ,k+1) )



               cc%CONV(i,j,k) = cc%CONV(i,j,k)/cc%V(i,j,k)
               cc%CONVminus(i,j,k) = cc%CONVminus(i,j,k)/cc%V(i,j,k)

               IB_ASSERT(abs(cc%CONV(i,j,k)) .lt. 1.0E5_WP, 'explicit', 'CONV blew')

               x =     (/grid%xm(i),  grid%ym(j),  grid%zm(k) /)
               if (cc%mask(i,j,k).eq.CC_MIXED) &
               x = x + (/cc%X(i,j,k), cc%Y(i,j,k), cc%Z(i,j,k)/)

               ! solution

               !!cc%sol(i,j,k) = exp(-time**2) * scalar(grid, x)
               cc%sol(i,j,k) = exp(-time)

               ! volume term

               !cc%rhs(i,j,k) = 0.0_PP   !- 2.0_WP * time * exp(-time**2) * scalar(grid, x)      &
                               !+ exp(-time**2) * ( gradient_x(grid, x)*(uvw%U(i,j,k) + uvw%U(i+1,j,k)) * 0.5_WP   &
                               !                  + gradient_y(grid, x)*(uvw%V(i,j,k) + uvw%V(i,j+1,k)) * 0.5_WP &
                               !                  + gradient_z(grid, x)*(uvw%W(i,j,k) + uvw%W(i,j,k+1)) * 0.5_WP)

            end do
         end do
      end do


      ! Explicit Scheme

      do k=grid%kmin_,grid%kmax_
         do j=grid%jmin_,grid%jmax_
            do i=grid%imin_,grid%imax_

               if (cc%mask(i, j, k).eq.CC_EMPTY) cycle

               cc%sc(i,j,k) =  cc%scminus1(i,j,k)  - 0.5_WP * dt * &
                               ( 3.0_WP * cc%scminus1(i,j,k) - cc%scminus2(i,j,k))  ! + dt * cc%rhs(i,j,k)

               IB_ASSERT(abs(cc%sc(i,j,k)) .lt. 1.0_WP, 'explicit', 'scalar value blew')

            end do
         end do
      end do

      ierr = 0
      return

   end subroutine ab2_convection

end module ccscalar_explicit

! vim: set ts=3 sw=3 sts=3:

