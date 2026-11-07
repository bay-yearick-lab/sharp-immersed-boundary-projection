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


module ibpming
   use petscdmda
   use new_types
   use ibpm_types
   use types
   use lattice
   use flow
   use cfling
   use timing
   use parsing
   use parallel
   use time_integrating
   use exactsolution
   implicit none

contains

#undef __FUNCT__
#define __FUNCT__"redefine_velocity_begin"
   subroutine redefine_velocity_begin(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      call DMGlobalToLocalBegin(ltx%oface(1), uvw%gbl(1), INSERT_VALUES, uvw%lcl(1), ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), uvw%gbl(1), INSERT_VALUES, uvw%lcl(1), ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), uvw%gbl(2), INSERT_VALUES, uvw%lcl(2), ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), uvw%gbl(2), INSERT_VALUES, uvw%lcl(2), ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), uvw%gbl(3), INSERT_VALUES, uvw%lcl(3), ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), uvw%gbl(3), INSERT_VALUES, uvw%lcl(3), ierr)


      ierr = 0
      return

   end subroutine redefine_velocity_begin

#undef __FUNCT__
#define __FUNCT__"redefine_velocity_end"
   subroutine redefine_velocity_end(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      call VecZeroEntries(uvw%gbl(1), ierr)
      call VecZeroEntries(uvw%gbl(2), ierr)
      call VecZeroEntries(uvw%gbl(3), ierr)


      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ierr = 0
      return

   end subroutine redefine_velocity_end

#undef __FUNCT__
#define __FUNCT__"ibpm_init"
   subroutine ibpm_init(ib, ltx, uvw, ierr)
      use math_types
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      PetscScalar :: bs
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:), pointer :: u, v, w, pres

      ib%xL =  ltx%info(1)%up - ltx%info(1)%lo
      ib%yL =  ltx%info(2)%up - ltx%info(2)%lo
      ib%zL =  ltx%info(3)%up - ltx%info(3)%lo

      ! create global vectors

      call DMCreateGlobalVector(ltx%cell, ib%pres, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell4, ib%sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell4, ib%vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell, ib%sc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell3, ib%IplusL, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%oface(1), ib%old_u, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%oface(2), ib%old_v, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%oface(3), ib%old_w, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell, ib%old_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell, ib%phi, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%gbl(1), ib%gradx_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%gbl(2), ib%grady_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%gbl(3), ib%gradz_pres, ierr) ; IB_CHECK_PETSC(ierr)

      ! create local vectors

      call DMCreateLocalVector(ltx%cell, ib%lclpres, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%oface(1), ib%lclold_u, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%oface(2), ib%lclold_v, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%oface(3), ib%lclold_w, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%lcl(1), ib%lclgradx_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%lcl(2), ib%lclgrady_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(uvw%lcl(3), ib%lclgradz_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(ib%lclpres, ib%lclold_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call VecDuplicate(ib%lclpres, ib%lclphi, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell3, ib%lclIplusL, ierr) ; IB_CHECK_PETSC(ierr)

      ! unpack coordinates

      call DMDAVecGetArrayF90(ltx%center(1), ltx%dL(1), ib%dx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%center(2), ltx%dL(2), ib%dy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%center(3), ltx%dL(3), ib%dz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%center(1), ltx%Lm(1), ib%xm, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%center(2), ltx%Lm(2), ib%ym, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%center(3), ltx%Lm(3), ib%zm, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

!!!   Grid Stretch
!      ! loop indexes per processor
!
!      call DMDAGetGhostCorners(ltx%outer(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=r,r+m-1
!         ib%x(i) = ib%x(i) + 1.0_WP * (1.0_WP - ib%x(i)) * (1.0_WP - 2.0_WP*ib%x(i)) * ib%x(i)
!      end do
!
!      call DMDAGetGhostCorners(ltx%outer(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do j=r,r+m-1
!         ib%y(j) = ib%y(j) + 1.0_WP * (1.0_WP - ib%y(j)) * (1.0_WP - 2.0_WP*ib%y(j)) * ib%y(j)
!      end do
!
!      call DMDAGetGhostCorners(ltx%outer(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!!      if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )  then
!!         print*, ib%z
!!         print*, "--------------------"
!!      end if
!
!      do k=r,r+m-1
!         !ib%z(k) = ib%z(k) + 1.0_WP * (1.0_WP - ib%z(k))**2 * ib%z(k)
!!         ib%z(k) = ib%z(k) + 1.0_WP * (1.0_WP - ib%z(k)) * (1.0_WP - 2.0_WP*ib%z(k)) * ib%z(k)
!      end do
!
!!      if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )  print*, ib%z
!
!      call DMDAVecRestoreArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=1, 3
!         call DMLocalToLocalBegin(ltx%outer(i), ltx%L(i), INSERT_VALUES, ltx%L(i), ierr)
!         call DMLocalToLocalEnd(ltx%outer(i), ltx%L(i), INSERT_VALUES, ltx%L(i), ierr)
!      end do
!
!      do i=1, 3
!         call DMDAVecGetArrayF90(ltx%outer(i), ltx%L(i), ib%x, ierr);IB_CHECK_PETSC(ierr)
!         call DMDAGetGhostCorners(ltx%outer(i), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!         bs =  ltx%info(i)%up - ltx%info(i)%lo
!
!         if (ltx%info(i)%rank .eq. 0) then
!            do j=r, r+1
!               ib%x(j) = ib%x(j) - bs
!            end do
!            !if (ltx%info(1)%rank .eq. 0 .and. ltx%info(2)%rank .eq. 0 .and. ltx%info(3)%rank .eq. 0 )  then
!            !   print*, "i = ", i, "rank = left"
!            !   print*, ib%x
!            !   print*, "-------------------------------------------------------"
!            !end if
!        end if
!
!         if (ltx%info(i)%rank .eq. ltx%info(i)%proc -1) then
!            do j=r+m-2, r+m-1
!               ib%x(j) = ib%x(j) + bs
!            end do
!!            if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )  then
!!               print*, "i = ", i, "rank = right"
!!               print*, ib%x
!!               print*, "-------------------------------------------------------"
!!            end if
!         end if
!         call DMDAVecRestoreArrayF90(ltx%outer(i), ltx%L(i), ib%x, ierr);IB_CHECK_PETSC(ierr)
!      end do
!
!      call DMDAVecGetArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)
!
!      ! loop indexes per processor
!
!      call DMDAGetCorners(ltx%center(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=r,r+m-1
!         ib%dx(i) = ib%x(i+1) - ib%x(i)
!      end do
!
!      call DMDAGetCorners(ltx%center(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do j=r,r+m-1
!         ib%dy(j) = ib%y(j+1) - ib%y(j)
!      end do
!
!      call DMDAGetCorners(ltx%center(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do k=r,r+m-1
!         ib%dz(k) = ib%z(k+1) - ib%z(k)
!      end do
!
!      call DMDAVecRestoreArrayF90(ltx%center(1), ltx%dL(1), ib%dx, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%center(2), ltx%dL(2), ib%dy, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%center(3), ltx%dL(3), ib%dz, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=1, 3
!         call DMLocalToLocalBegin(ltx%center(i), ltx%dL(i), INSERT_VALUES, ltx%dL(i), ierr)
!         call DMLocalToLocalEnd(ltx%center(i), ltx%dL(i), INSERT_VALUES, ltx%dL(i), ierr)
!      end do
!
!      call DMDAVecGetArrayF90(ltx%center(1), ltx%dL(1), ib%dx, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%center(2), ltx%dL(2), ib%dy, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%center(3), ltx%dL(3), ib%dz, ierr);IB_CHECK_PETSC(ierr)
!
!      ! loop indexes per processor
!
!      call DMDAGetCorners(ltx%center(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=r,r+m-1
!         ib%xm(i) = (ib%x(i+1) + ib%x(i)) /2.0_WP
!      end do
!
!      call DMDAGetCorners(ltx%center(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do j=r,r+m-1
!         ib%ym(j) = (ib%y(j+1) + ib%y(j)) /2.0_WP
!      end do
!
!      call DMDAGetCorners(ltx%center(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do k=r,r+m-1
!         ib%zm(k) = (ib%z(k+1) + ib%z(k)) /2.0_WP
!      end do
!
!      call DMDAVecRestoreArrayF90(ltx%center(1), ltx%Lm(1), ib%xm, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%center(2), ltx%Lm(2), ib%ym, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%center(3), ltx%Lm(3), ib%zm, ierr);IB_CHECK_PETSC(ierr)
!
!      do i=1, 3
!         call DMLocalToLocalBegin(ltx%center(i), ltx%Lm(i), INSERT_VALUES, ltx%Lm(i), ierr)
!         call DMLocalToLocalEnd(ltx%center(i), ltx%Lm(i), INSERT_VALUES, ltx%Lm(i), ierr)
!      end do
!
!      call DMDAVecGetArrayF90(ltx%center(1), ltx%Lm(1), ib%xm, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%center(2), ltx%Lm(2), ib%ym, ierr);IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(ltx%center(3), ltx%Lm(3), ib%zm, ierr);IB_CHECK_PETSC(ierr)
!
!      ! loop indexes per processor
!
!      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               ib%dV(i,j,k) = ib%dx(i) * ib%dy(j) * ib%dz(k)
!
!            end do
!         end do
!      end do
!
!      call DMDAVecRestoreArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)
!
!      call DMLocalToLocalBegin(ltx%cell, ltx%dV, INSERT_VALUES, ltx%dV, ierr)
!      call DMLocalToLocalEnd(ltx%cell, ltx%dV, INSERT_VALUES, ltx%dV, ierr)
!
!      call DMDAVecGetArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)

      ! type of pressure update: INCREMENTAL_UPDATE or VISCOUS_CORRECTED_UPDATE
      ib%pressure_update_type = INCREMENTAL_UPDATE

      ! alpha = 1/Re
      ib%alpha = 1.0_WP /1600.0_WP

      ! loop indexes per processor

!      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      ! initializing cell-centered pressure terms
!
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x =     (/ ib%xm(i), ib%ym(j), ib%zm(k) /)
!
!               pres(i,j,k) = sin(twoPi*x(1)/ib%xL) &
!                           * cos(twoPi*x(2)/ib%yL) &
!                           * sin(twoPi*x(3)/ib%zL)
!
!            end do
!         end do
!      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%ym(j), ib%zm(k) /)
!              u(i,j,k) =  cos(twoPi*x(1)/ib%xL) * sin(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)
               u(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)
!              u(i,j,k) =  sin(x(1)) * cos(x(2)) * cos(x(3))
!              u(i,j,k) =  sin(twoPi*x(3)/ib%zL) + cos(twoPi*x(2)/ib%yL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%y(j), ib%zm(k) /)
!              v(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)
               v(i,j,k) =  cos(twoPi*x(1)/ib%xL) * sin(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)
!              v(i,j,k) = -cos(twoPi*x(1)/ib%xL) * sin(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)
!              v(i,j,k) =  sin(twoPi*x(1)/ib%xL) + cos(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%z(k) /)
!              w(i,j,k) = -2.0_WP * sin(twoPi*x(1)/ib%xL) * sin(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)
               w(i,j,k) = -2.0_WP * cos(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)
!              w(i,j,k) = 0.0_WP
!              w(i,j,k) = sin(twoPi*x(2)/ib%yL) + cos(twoPi*x(1)/ib%xL)

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%center(1), ltx%dL(1), ib%dx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%center(2), ltx%dL(2), ib%dy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%center(3), ltx%dL(3), ib%dz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%center(1), ltx%Lm(1), ib%xm, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%center(2), ltx%Lm(2), ib%ym, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%center(3), ltx%Lm(3), ib%zm, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MYLocalToGlobalBegin(ltx%oface(i), uvw%lcl(i), INSERT_VALUES, uvw%gbl(i), ierr)
      end do

      ierr = 0
      return

   end subroutine ibpm_init


   subroutine ibpm_cfl(ib, ltx, uvw, temp_cfl, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(cfl_t), pointer :: temp_cfl
      type(var_t), target :: uvw

      integer ::  ierr
      real(WP) :: global_cfl, cfl

      PetscInt :: d
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      !PetscInt :: vsize

      associate ( dx => ib%dx, dy => ib%dy, dz => ib%dz)

      cfl = 0.0_WP

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! get velocities
      d = 1
      call DMDAVecGetArrayF90(ltx%oface(d), uvw%lcl(d), u, ierr);IB_CHECK_PETSC(ierr)

      d = 2
      call DMDAVecGetArrayF90(ltx%oface(d), uvw%lcl(d), v, ierr);IB_CHECK_PETSC(ierr)

      d = 3
      call DMDAVecGetArrayF90(ltx%oface(d), uvw%lcl(d), w, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k =t,t+p-1
         do j =s,s+n-1
            do i =r,r+m-1

                cfl = max(cfl, max( -u (i  ,j  ,k  ), 0.0_WP) /(dx(i)**2) &
                             + max(  u (i+1,j  ,k  ), 0.0_WP) /(dx(i)**2) &
                             + max( -v (i  ,j  ,k  ), 0.0_WP) /(dy(j)**2) &
                             + max(  v (i  ,j+1,k  ), 0.0_WP) /(dy(j)**2) &
                             + max( -w (i  ,j  ,k  ), 0.0_WP) /(dz(k)**2) &
                             + max(  w (i  ,j  ,k+1), 0.0_WP) /(dz(k)**2) )

            end do
         end do
      end do
      !IB_GLOBAL_LDEBUG("cfl computed")

      cfl = cfl * dt
      global_cfl = 0.0_WP
      call parallel_max(cfl, global_cfl)

      call cfl_update(temp_cfl, state=CFL_SET, value=global_cfl)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MYLocalToGlobalBegin(ltx%oface(i), uvw%lcl(i), INSERT_VALUES, uvw%gbl(i), ierr)
      end do

      end associate

      ierr = 0
      return
   end subroutine ibpm_cfl

end module ibpming

! vim: set ts=3 sw=3 sts=3:
