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


module discretizing
   use petscdmda
   use new_types
   use ibpm_types
   use lattice
   use parallel
   use mmsing
   implicit none

contains


#undef __FUNCT__
#define __FUNCT__"face_area_init"
   subroutine face_area_init(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      PetscInt :: i, j, k, dim
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(:,:,:), pointer :: Ax, Ay, Az
      integer :: ierr

      associate ( dx => ib%dx, dy => ib%dy, dz => ib%dz)

      do dim=1,3
         call DMCreateLocalVector(ltx%oface(dim), ib%area(dim), ierr);IB_CHECK_PETSC(ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-2,t+p-1+2
         do j=s-2,s+n-1+2
            do i=r-2,r+m-1+2

               Ax(i,j,k) = dy(j) * dz(k)

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-2,t+p-1+2
         do j=s-2,s+n-1+2
            do i=r-2,r+m-1+2

               Ay(i,j,k) = dx(i) * dz(k)

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-2,t+p-1+2
         do j=s-2,s+n-1+2
            do i=r-2,r+m-1+2

               Az(i,j,k) = dx(i) * dy(j)

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call DMLocalToLocalBegin(ltx%oface(i), ib%area(i), INSERT_VALUES, ib%area(i), ierr)
         call DMLocalToLocalEnd(ltx%oface(i), ib%area(i), INSERT_VALUES, ib%area(i), ierr)
      end do

      ierr = 0
      return

      end associate
   end subroutine face_area_init


#undef __FUNCT__
#define __FUNCT__"divergence"
   subroutine divergence(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar :: dV
      PetscScalar, dimension(:,:,:), pointer :: Ax, Ay, Az
      PetscScalar, dimension(:,:,:,:), pointer :: divx  , divy  , divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx , grady , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      integer :: ierr

      associate ( V => ib%dV )

      ! cell-centered divs
      call DMCreateLocalVector(ltx%cell2, ib%divx, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divy, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divz, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      ! cell-centered grads
      call DMCreateLocalVector(ltx%cell2, ib%gradx, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%grady, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%gradz, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      ! div_1
      call DMCreateLocalVector(ltx%cell2, ib%divx_u, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divx_v, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divx_w, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_2
      call DMCreateLocalVector(ltx%cell2, ib%divy_u, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divy_v, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divy_w, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_3
      call DMCreateLocalVector(ltx%cell2, ib%divz_u, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divz_v, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%divz_w, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      ! get face areas
      call DMDAVecGetArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               ! div_1
               divx_u(0,i,j,k) = -sum(Ax(i-1:i  ,j,k)) * 0.5_WP
               divx_u(1,i,j,k) = +sum(Ax(i  :i+1,j,k)) * 0.5_WP

               ! div_2
               divy_u(0,i,j,k) = -sum(Ax(i  ,j-1:j,k)) * 0.5_WP
               divy_u(1,i,j,k) = +sum(Ax(i+1,j-1:j,k)) * 0.5_WP

               ! div_3
               divz_u(0,i,j,k) = -sum(Ax(i  ,j,k-1:k)) * 0.5_WP
               divz_u(1,i,j,k) = +sum(Ax(i+1,j,k-1:k)) * 0.5_WP

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               ! div_1
               divx_v(0,i,j,k) = -sum(Ay(i-1:i,j  ,k)) * 0.5_WP
               divx_v(1,i,j,k) = +sum(Ay(i-1:i,j+1,k)) * 0.5_WP

               ! div_2
               divy_v(0,i,j,k) = -sum(Ay(i,j-1:j  ,k)) * 0.5_WP
               divy_v(1,i,j,k) = +sum(Ay(i,j  :j+1,k)) * 0.5_WP

               ! div_3
               divz_v(0,i,j,k) = -sum(Ay(i,j  ,k-1:k)) * 0.5_WP
               divz_v(1,i,j,k) = +sum(Ay(i,j+1,k-1:k)) * 0.5_WP

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               ! div_1
               divx_w(0,i,j,k) = -sum(Az(i-1:i,j,k  )) * 0.5_WP
               divx_w(1,i,j,k) = +sum(Az(i-1:i,j,k+1)) * 0.5_WP

               ! div_2
               divy_w(0,i,j,k) = -sum(Az(i,j-1:j,k  )) * 0.5_WP
               divy_w(1,i,j,k) = +sum(Az(i,j-1:j,k+1)) * 0.5_WP

               ! div_3
               divz_w(0,i,j,k) = -sum(Az(i,j,k-1:k  )) * 0.5_WP
               divz_w(1,i,j,k) = +sum(Az(i,j,k  :k+1)) * 0.5_WP

            end do
         end do
      end do

      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               ! div_x
               divx(0,i,j,k) = - Ax(i  ,j  ,k  )
               divx(1,i,j,k) = + Ax(i+1,j  ,k  )

               ! div_y
               divy(0,i,j,k) = - Ay(i  ,j  ,k  )
               divy(1,i,j,k) = + Ay(i  ,j+1,k  )

               ! div_z
               divz(0,i,j,k) = - Az(i  ,j  ,k  )
               divz(1,i,j,k) = + Az(i  ,j  ,k+1)

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               dV = sum(ib%dV(i-1:i,j,k)) * 0.5_WP

               ! cc grad_x
               gradx(0,i,j,k) = -sum(Ax(i-1:i  ,j,k)) * 0.5_WP /dV
               gradx(1,i,j,k) = +sum(Ax(i  :i+1,j,k)) * 0.5_WP /dV

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               dV = sum(ib%dV(i,j-1:j,k)) * 0.5_WP

               ! cc grad_y
               grady(0,i,j,k) = -sum(Ay(i,j-1:j  ,k)) * 0.5_WP /dV
               grady(1,i,j,k) = +sum(Ay(i,j  :j+1,k)) * 0.5_WP /dV

            end do
         end do
      end do

      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t-1,t+p-1+1
         do j=s-1,s+n-1+1
            do i=r-1,r+m-1+1

               dV = sum(ib%dV(i,j,k-1:k)) * 0.5_WP

               ! cc grad_z
               gradz(0,i,j,k) = -sum(Az(i,j,k-1:k  )) * 0.5_WP /dV
               gradz(1,i,j,k) = +sum(Az(i,j,k  :k+1)) * 0.5_WP /dV

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%gradx, INSERT_VALUES, ib%gradx, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradx, INSERT_VALUES, ib%gradx, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%grady, INSERT_VALUES, ib%grady, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%grady, INSERT_VALUES, ib%grady, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%gradz, INSERT_VALUES, ib%gradz, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradz, INSERT_VALUES, ib%gradz, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%divx, INSERT_VALUES, ib%divx, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divx, INSERT_VALUES, ib%divx, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divy, INSERT_VALUES, ib%divy, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divy, INSERT_VALUES, ib%divy, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divz, INSERT_VALUES, ib%divz, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divz, INSERT_VALUES, ib%divz, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%divx_u, INSERT_VALUES, ib%divx_u, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divx_u, INSERT_VALUES, ib%divx_u, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divx_v, INSERT_VALUES, ib%divx_v, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divx_v, INSERT_VALUES, ib%divx_v, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divx_w, INSERT_VALUES, ib%divx_w, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divx_w, INSERT_VALUES, ib%divx_w, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%divy_u, INSERT_VALUES, ib%divy_u, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divy_u, INSERT_VALUES, ib%divy_u, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divy_v, INSERT_VALUES, ib%divy_v, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divy_v, INSERT_VALUES, ib%divy_v, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divy_w, INSERT_VALUES, ib%divy_w, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divy_w, INSERT_VALUES, ib%divy_w, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%divz_u, INSERT_VALUES, ib%divz_u, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divz_u, INSERT_VALUES, ib%divz_u, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divz_v, INSERT_VALUES, ib%divz_v, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divz_v, INSERT_VALUES, ib%divz_v, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%divz_w, INSERT_VALUES, ib%divz_w, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%divz_w, INSERT_VALUES, ib%divz_w, ierr)

      ierr = 0
      return

      end associate
   end subroutine divergence

#undef __FUNCT__
#define __FUNCT__"gradient"
   subroutine gradient(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar :: V11, V22, V33, V12, V13, V23
      PetscScalar :: A11m, A11, A11p
      PetscScalar :: A22m, A22, A22p
      PetscScalar :: A33m, A33, A33p
      PetscScalar :: A12m, A12, A12p, A21m, A21, A21p
      PetscScalar :: A13m, A13, A13p, A31m, A31, A31p
      PetscScalar :: A23m, A23, A23p, A32m, A32, A32p
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      PetscScalar, dimension(:,:,:), pointer :: Ax, Ay, Az
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_y, grady_x, gradx_z, gradz_x, grady_z, gradz_y
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      integer :: ierr

      ! creating
      call DMCreateLocalVector(ltx%cell2, ib%gradx_x, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%grady_y, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%gradz_z, ierr) ; IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell2, ib%gradx_y, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%grady_x, ierr) ; IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell2, ib%gradx_z, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%gradz_x, ierr) ; IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell2, ib%grady_z, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateLocalVector(ltx%cell2, ib%gradz_y, ierr) ; IB_CHECK_PETSC(ierr)

      ! unpacking
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      ! loop index
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1+1
         do j=s,s+n-1+1
            do i=r,r+m-1+1

               ! UU block minus

               V11 = ib%dV(i-1,j,k)

               ! Ax interpolated in x-direction
               A11m = 0.5_WP * sum(Ax(i-2:i-1,j,k))
               A11  = 0.5_WP * sum(Ax(i-1:i  ,j,k))
               A11p = 0.5_WP * sum(Ax(i  :i+1,j,k))

               ! gradx_x (gradx interpolated in x, or A111 is exact)
               gradx_x(0,i,j,k) = -Ax(i-1,j,k)/V11
               gradx_x(1,i,j,k) =  Ax(i  ,j,k)/V11

               ! UV block minus

               ! volume interpolated in x and y direction
               V12 = 0.25_WP * (sum(ib%dV(i-1:i,j-1,k)) + sum(ib%dV(i-1:i,j,k)))

               ! Ax interpolated in y-direction
               A12m = 0.5_WP * sum(Ax(i-1,j-1:j,k))
               A12  = 0.5_WP * sum(Ax(i  ,j-1:j,k))
               A12p = 0.5_WP * sum(Ax(i+1,j-1:j,k))

               ! gradx_y (gradx interpolated in x, or A121)
               gradx_y(0,i,j,k) = - 0.5_WP * (A12m + A12) / (2.0_WP * V12)
               gradx_y(1,i,j,k) =   0.5_WP * (A12 + A12p) / (2.0_WP * V12)

               ! UW block minus

               ! volume interpolated in x and z direction
               V13 = 0.25_WP * (sum(ib%dV(i-1:i,j,k-1)) + sum(ib%dV(i-1:i,j,k)))

               ! Ax interpolated in z-direction
               A13m = 0.5_WP * sum(Ax(i-1,j,k-1:k))
               A13  = 0.5_WP * sum(Ax(i  ,j,k-1:k))
               A13p = 0.5_WP * sum(Ax(i+1,j,k-1:k))

               ! gradx_z (gradx interpolated in z, or A131)
               gradx_z(0,i,j,k) = - 0.5_WP * (A13m + A13) / (2.0_WP * V13)
               gradx_z(1,i,j,k) =   0.5_WP * (A13 + A13p) / (2.0_WP * V13)

            end do
         end do
      end do

      ! loop index
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1+1
         do j=s,s+n-1+1
            do i=r,r+m-1+1

               ! UV block minus

               ! volume interpolated in x and y direction
               V12 = 0.25_WP * (sum(ib%dV(i-1:i,j-1,k)) + sum(ib%dV(i-1:i,j,k)))

               ! Ay interpolated in x-direction
               A21m = 0.5_WP * sum(Ay(i-1:i,j-1,k))
               A21  = 0.5_WP * sum(Ay(i-1:i,j  ,k))
               A21p = 0.5_WP * sum(Ay(i-1:i,j+1,k))

               ! grady_x (A212)
               grady_x(0,i,j,k) = - 0.5_WP * (A21m + A21) / (2.0_WP * V12)
               grady_x(1,i,j,k) =   0.5_WP * (A21 + A21p) / (2.0_WP * V12)

               ! VV block minus

               V22 = ib%dV(i,j-1,k)

               ! Ay interpolated in y-direction
               A22m = 0.5_WP * sum(Ay(i,j-2:j-1,k))
               A22  = 0.5_WP * sum(Ay(i,j-1:j  ,k))
               A22p = 0.5_WP * sum(Ay(i,j  :j+1,k))

               ! grady_y (grady interpolated in y, or A222 is exact)
               grady_y(0,i,j,k) = -Ay(i,j-1,k)/V22
               grady_y(1,i,j,k) =  Ay(i,j  ,k)/V22

               ! VW block

               ! volume interpolated in y and z direction
               V23 = 0.25_WP * (sum(ib%dV(i,j-1:j,k-1)) + sum(ib%dV(i,j-1:j,k)))

               ! Ay interpolated in z-direction
               A23m = 0.5_WP * sum(Ay(i,j-1,k-1:k))
               A23  = 0.5_WP * sum(Ay(i,j  ,k-1:k))
               A23p = 0.5_WP * sum(Ay(i,j+1,k-1:k))

               ! grady_z (A232)
               grady_z(0,i,j,k) = - 0.5_WP * (A23m + A23) / (2.0_WP * V23)
               grady_z(1,i,j,k) =   0.5_WP * (A23 + A23p) / (2.0_WP * V23)

            end do
         end do
      end do

      ! loop index
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1+1
         do j=s,s+n-1+1
            do i=r,r+m-1+1

               ! UW block minus

               ! volume interpolated in x and z direction
               V13 = 0.25_WP * (sum(ib%dV(i-1:i,j,k-1)) + sum(ib%dV(i-1:i,j,k)))

               ! Az interpolated in x-direction
               A31m = 0.5_WP * sum(Az(i-1:i,j,k-1))
               A31  = 0.5_WP * sum(Az(i-1:i,j,k  ))
               A31p = 0.5_WP * sum(Az(i-1:i,j,k+1))

               ! gradz_x (A313)
               gradz_x(0,i,j,k) = - 0.5_WP * (A31m + A31) / (2.0_WP * V13)
               gradz_x(1,i,j,k) =   0.5_WP * (A31 + A31p) / (2.0_WP * V13)

               ! VW block

               ! volume interpolated in y and z direction
               V23 = 0.25_WP * (sum(ib%dV(i,j-1:j,k-1)) + sum(ib%dV(i,j-1:j,k)))

               ! Az interpolated in y-direction
               A32m = 0.5_WP * sum(Az(i,j-1:j,k-1))
               A32  = 0.5_WP * sum(Az(i,j-1:j,k  ))
               A32p = 0.5_WP * sum(Az(i,j-1:j,k+1))

               ! gradz_y (A323)
               gradz_y(0,i,j,k) = - 0.5_WP * (A32m + A32) / (2.0_WP * V23)
               gradz_y(1,i,j,k) =   0.5_WP * (A32 + A32p) / (2.0_WP * V23)

               ! WW block minus

               V33 = ib%dV(i,j,k-1)

               ! Az interpolated in z-direction
               A33m = 0.5_WP * sum(Az(i,j,k-2:k-1))
               A33  = 0.5_WP * sum(Az(i,j,k-1:k  ))
               A33p = 0.5_WP * sum(Az(i,j,k  :k+1))

               ! gradz_z (gradz interpolated in z, or A333 is exact)

               gradz_z(0,i,j,k) = -Az(i,j,k-1)/V33
               gradz_z(1,i,j,k) =  Az(i,j,k  )/V33

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%area(1), Ax, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%area(2), Ay, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%area(3), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%gradx_x, INSERT_VALUES, ib%gradx_x, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradx_x, INSERT_VALUES, ib%gradx_x, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%grady_y, INSERT_VALUES, ib%grady_y, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%grady_y, INSERT_VALUES, ib%grady_y, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%gradz_z, INSERT_VALUES, ib%gradz_z, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradz_z, INSERT_VALUES, ib%gradz_z, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%gradx_y, INSERT_VALUES, ib%gradx_y, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradx_y, INSERT_VALUES, ib%gradx_y, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%grady_x, INSERT_VALUES, ib%grady_x, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%grady_x, INSERT_VALUES, ib%grady_x, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%grady_z, INSERT_VALUES, ib%grady_z, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%grady_z, INSERT_VALUES, ib%grady_z, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%gradz_y, INSERT_VALUES, ib%gradz_y, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradz_y, INSERT_VALUES, ib%gradz_y, ierr)

      call DMLocalToLocalBegin(ltx%cell2, ib%gradx_z, INSERT_VALUES, ib%gradx_z, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradx_z, INSERT_VALUES, ib%gradx_z, ierr)
      call DMLocalToLocalBegin(ltx%cell2, ib%gradz_x, INSERT_VALUES, ib%gradz_x, ierr)
      call DMLocalToLocalEnd(ltx%cell2, ib%gradz_x, INSERT_VALUES, ib%gradz_x, ierr)

      ierr = 0
      return

   end subroutine gradient


#undef __FUNCT__
#define __FUNCT__"divergence_assembly"
   subroutine divergence_assembly(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      PetscScalar, dimension(:,:,:), pointer :: sc, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y
      integer :: ierr

      PetscInt :: l
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      associate (PetscL11 => ib%PetscL11, PetscL22 => ib%PetscL22, PetscL33 => ib%PetscL33)

      ! create local vectors

      call DMCreateLocalVector(ltx%cell4, ib%sol, ierr) ; IB_CHECK_PETSC(ierr)

      ! unpacking

      call DMDAVecGetArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

!!!!  FOR DIV_3
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x =     (/ ib%xm(i), ib%ym(j), ib%z(k) /)
!
!              vec(2,i,j,k) =  divz_u(0,i,j,k) *  &
!                                                (gradz_x(0,i  ,j  ,k  ) * u(i  ,j  ,k-1) &
!                                              +  gradz_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ) &
!                                              +  gradx_z(0,i  ,j  ,k  ) * w(i-1,j  ,k  ) &
!                                              +  gradx_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
!                            + divz_u(1,i,j,k) * &
!                                                (gradz_x(0,i+1,j  ,k  ) * u(i+1,j  ,k-1) &
!                                              +  gradz_x(1,i+1,j  ,k  ) * u(i+1,j  ,k  ) &
!                                              +  gradx_z(0,i+1,j  ,k  ) * w(i  ,j  ,k  ) &
!                                              +  gradx_z(1,i+1,j  ,k  ) * w(i+1,j  ,k  ))
!
!
!
!vec(2,i,j,k) = vec(2,i,j,k) + divz_v(0,i,j,k) * &
!                                                (gradz_y(0,i  ,j  ,k  ) * v(i  ,j  ,k-1) &
!                                              +  gradz_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ) &
!                                              +  grady_z(0,i  ,j  ,k  ) * w(i  ,j-1,k  ) &
!                                              +  grady_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
!                            + divz_v(1,i,j,k) * &
!                                                (gradz_y(0,i  ,j+1,k  ) * v(i  ,j+1,k-1) &
!                                              +  gradz_y(1,i  ,j+1,k  ) * v(i  ,j+1,k  ) &
!                                              +  grady_z(0,i  ,j+1,k  ) * w(i  ,j  ,k  ) &
!                                              +  grady_z(1,i  ,j+1,k  ) * w(i  ,j+1,k  ))
!
!vec(2,i,j,k) = vec(2,i,j,k) + divz_w(0,i,j,k) * &
!                                                (gradz_z(0,i  ,j  ,k  ) * w(i  ,j  ,k-1) &
!                                              +  gradz_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
!                            + divz_w(1,i,j,k) * &
!                                                (gradz_z(0,i  ,j  ,k+1) * w(i  ,j  ,k  ) &
!                                              +  gradz_z(1,i  ,j  ,k+1) * w(i  ,j  ,k+1))
!
!               vec(2,i,j,k) = vec(2,i,j,k) / (0.5_WP * sum(ib%dV(i,j,k-1:k)))
!
!               sol(2,i,j,k) = div_lap_u(2, ib, x)
!
!            end do
!         end do
!      end do
!
!!!  FOR DIV_2
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x =     (/ ib%xm(i), ib%y(j), ib%zm(k) /)
!
!              vec(1,i,j,k) =  divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * u(i  ,j-1,k  ) &
!                                              +  grady_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ) &
!                                              +  gradx_y(0,i  ,j  ,k  ) * v(i-1,j  ,k  ) &
!                                              +  gradx_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ))&
!                            + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * u(i+1,j-1,k  ) &
!                                              +  grady_x(1,i+1,j  ,k  ) * u(i+1,j  ,k  ) &
!                                              +  gradx_y(0,i+1,j  ,k  ) * v(i  ,j  ,k  ) &
!                                              +  gradx_y(1,i+1,j  ,k  ) * v(i+1,j  ,k  ))
!
!vec(1,i,j,k) = vec(1,i,j,k) + divy_v(0,i,j,k) * (grady_y(0,i  ,j  ,k  ) * v(i  ,j-1,k  ) &
!                                              +  grady_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ))&
!                            + divy_v(1,i,j,k) * (grady_y(0,i  ,j+1,k  ) * v(i  ,j  ,k  ) &
!                                              +  grady_y(1,i  ,j+1,k  ) * v(i  ,j+1,k  ))
!
!
!vec(1,i,j,k) = vec(1,i,j,k) + divy_w(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * v(i  ,j  ,k-1) &
!                                              +  gradz_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ) &
!                                              +  grady_z(0,i  ,j  ,k  ) * w(i  ,j-1,k  ) &
!                                              +  grady_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
!                            + divy_w(1,i,j,k) * (gradz_y(0,i  ,j  ,k+1) * v(i  ,j  ,k  ) &
!                                              +  gradz_y(1,i  ,j  ,k+1) * v(i  ,j  ,k+1) &
!                                              +  grady_z(0,i  ,j  ,k+1) * w(i  ,j-1,k+1) &
!                                              +  grady_z(1,i  ,j  ,k+1) * w(i  ,j  ,k+1))
!
!               vec(1,i,j,k) = vec(1,i,j,k) / (0.5_WP * sum(ib%dV(i,j-1:j,k)))
!
!               sol(1,i,j,k) = div_lap_u(1, ib, x)
!
!            end do
!         end do
!      end do
!
!!!!  FOR DIV_1
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x =     (/ ib%x(i), ib%ym(j), ib%zm(k) /)
!
!               vec(0,i,j,k) = divx_u(0,i,j,k) * (gradx_x(0,i  ,j  ,k  ) * u(i-1,j  ,k  ) &
!                                              +  gradx_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ))&
!                            + divx_u(1,i,j,k) * (gradx_x(0,i+1,j  ,k  ) * u(i  ,j  ,k  ) &
!                                              +  gradx_x(1,i+1,j  ,k  ) * u(i+1,j  ,k  ))
!
!vec(0,i,j,k) = + divx_v(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * u(i  ,j-1,k  ) &
!                                              +  grady_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ) &
!                                              +  gradx_y(0,i  ,j  ,k  ) * v(i-1,j  ,k  ) &
!                                              +  gradx_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ))&
!                            + divx_v(1,i,j,k) * (grady_x(0,i  ,j+1,k  ) * u(i  ,j  ,k  ) &
!                                              +  grady_x(1,i  ,j+1,k  ) * u(i  ,j+1,k  ) &
!                                              +  gradx_y(0,i  ,j+1,k  ) * v(i-1,j+1,k  ) &
!                                              +  gradx_y(1,i  ,j+1,k  ) * v(i  ,j+1,k  ))
!
!vec(0,i,j,k) =  + divx_w(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * u(i  ,j  ,k-1) &
!                                              +  gradz_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ) &
!                                              +  gradx_z(0,i  ,j  ,k  ) * w(i-1,j  ,k  ) &
!                                              +  gradx_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
!                            + divx_w(1,i,j,k) * (gradz_x(0,i  ,j  ,k+1) * u(i  ,j  ,k  ) &
!                                              +  gradz_x(1,i  ,j  ,k+1) * u(i  ,j  ,k+1) &
!                                              +  gradx_z(0,i  ,j  ,k+1) * w(i-1,j  ,k+1) &
!                                              +  gradx_z(1,i  ,j  ,k+1) * w(i  ,j  ,k+1))
!
!               vec(0,i,j,k) = vec(0,i,j,k) / (0.5_WP * sum(ib%dV(i-1:i,j,k)))
!
!               sol(0,i,j,k) = div_lap_u(0, ib, x)
!
!            end do
!         end do
!      end do

      ! create L11
      call DMCreateMatrix(ltx%cell, PetscL11, ierr);IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(ltx%cell, ib%sc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%sc, sc, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               sc(i,j,k) = u(i,j,k)

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k


               l = 1
               val(l) = divx_w(0,i,j,k) * gradz_x(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = divx_v(0,i,j,k) * grady_x(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = divx_u(0,i,j,k) * gradx_x(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  ) &
                      + divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  ) &
                      + divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) =  divx_u(1,i,j,k) * gradx_x(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = divx_v(1,i,j,k) * grady_x(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = divx_w(1,i,j,k) * gradz_x(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1

               call MatSetValuesStencil(PetscL11, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%sc, sc, ierr);IB_CHECK_PETSC(ierr)
      ! Block L11 times u
      call MatMult(PetscL11, ib%sc, ib%num, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               ! add off-diagonal terms from block uv

               num(i,j,k) = num(i,j,k) + divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * v(i-1,j  ,k  ) &
                                                         +  gradx_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ))&
                                       + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * v(i-1,j+1,k  ) &
                                                         +  gradx_y(1,i  ,j+1,k  ) * v(i  ,j+1,k  ))
               ! add off-diagonal terms from block uw

               num(i,j,k) = num(i,j,k) + divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * w(i-1,j  ,k  ) &
                                                         +  gradx_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
                                       + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * w(i-1,j  ,k+1) &
                                                         +  gradx_z(1,i  ,j  ,k+1) * w(i  ,j  ,k+1))

               vec(0,i,j,k) = num(i,j,k) / (0.5_WP * sum(ib%dV(i-1:i,j,k)))

               sol(0,i,j,k) = div_lap_u(0, ib, x)

            end do
         end do
      end do

      ! create L22
      call DMCreateMatrix(ltx%cell, PetscL22, ierr);IB_CHECK_PETSC(ierr)
      call VecSet(ib%num, 0.0_WP, ierr);IB_CHECK_PETSC(ierr)
      call VecSet(ib%sc, 0.0_WP, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               sc(i,j,k) = v(i,j,k)

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k


               l = 1
               val(l) = divy_w(0,i,j,k) * gradz_y(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = divy_v(0,i,j,k) * grady_y(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = divy_u(0,i,j,k) * gradx_y(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  ) &
                      + divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  ) &
                      + divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) =  divy_u(1,i,j,k) * gradx_y(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = divy_v(1,i,j,k) * grady_y(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = divy_w(1,i,j,k) * gradz_y(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1

               call MatSetValuesStencil(PetscL22, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL22, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL22, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%sc, sc, ierr);IB_CHECK_PETSC(ierr)

      ! Block L22 times v
      call MatMult(PetscL22, ib%sc, ib%num, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               ! add off-diagonal terms from block vu

               num(i,j,k) = num(i,j,k) + divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * u(i  ,j-1,k  ) &
                                                         +  grady_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ))&
                                       + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * u(i+1,j-1,k  ) &
                                                         +  grady_x(1,i+1,j  ,k  ) * u(i+1,j  ,k  ))
               ! add off-diagonal terms from block vw

               num(i,j,k) = num(i,j,k) + divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * w(i  ,j-1,k  ) &
                                                         +  grady_z(1,i  ,j  ,k  ) * w(i  ,j  ,k  ))&
                                       + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * w(i  ,j-1,k+1) &
                                                         +  grady_z(1,i  ,j  ,k+1) * w(i  ,j  ,k+1))

               vec(1,i,j,k) = num(i,j,k) / (0.5_WP * sum(ib%dV(i,j-1:j,k)))

               sol(1,i,j,k) = div_lap_u(1, ib, x)

            end do
         end do
      end do

      ! create L33
      call DMCreateMatrix(ltx%cell, PetscL33, ierr);IB_CHECK_PETSC(ierr)
      call VecSet(ib%num, 0.0_WP, ierr);IB_CHECK_PETSC(ierr)
      call VecSet(ib%sc, 0.0_WP, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               sc(i,j,k) = w(i,j,k)

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k


               l = 1
               val(l) = divz_w(0,i,j,k) * gradz_z(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = divz_v(0,i,j,k) * grady_z(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = divz_u(0,i,j,k) * gradx_z(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  ) &
                      + divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  ) &
                      + divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) =  divz_u(1,i,j,k) * gradx_z(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = divz_v(1,i,j,k) * grady_z(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = divz_w(1,i,j,k) * gradz_z(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1

               call MatSetValuesStencil(PetscL33, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL33, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL33, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%sc, sc, ierr);IB_CHECK_PETSC(ierr)

      ! Block L33 times w
      call MatMult(PetscL33, ib%sc, ib%num, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               ! add off-diagonal terms from block wu

               num(i,j,k) = num(i,j,k) + divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * u(i  ,j  ,k-1) &
                                                         +  gradz_x(1,i  ,j  ,k  ) * u(i  ,j  ,k  ))&
                                       + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * u(i+1,j  ,k-1) &
                                                         +  gradz_x(1,i+1,j  ,k  ) * u(i+1,j  ,k  ))
               ! add off-diagonal terms from block wv

               num(i,j,k) = num(i,j,k) + divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * v(i  ,j  ,k-1) &
                                                         +  gradz_y(1,i  ,j  ,k  ) * v(i  ,j  ,k  ))&
                                       + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * v(i  ,j+1,k-1) &
                                                         +  gradz_y(1,i  ,j+1,k  ) * v(i  ,j+1,k  ))

               vec(2,i,j,k) = num(i,j,k) / (0.5_WP * sum(ib%dV(i,j,k-1:k)))

               sol(2,i,j,k) = div_lap_u(2, ib, x)

            end do
         end do
      end do

      ! Destroy L operator
      call MatDestroy(PetscL11, ierr)
      call MatDestroy(PetscL22, ierr)
      call MatDestroy(PetscL33, ierr)
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%sc, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine divergence_assembly

#undef __FUNCT__
#define __FUNCT__"convective_grad"
   subroutine convective_grad(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      PetscScalar :: dV
      PetscScalar :: u_nm, v_nm, w_nm
      PetscScalar :: u_np, v_np, w_np
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: sc, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y
      integer :: ierr

      ! scatter values

      do i=1,3
         call DMGlobalToLocalBegin(ltx%oface(1), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(1), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking

      call DMDAVecGetArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! i = 1

               x  = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               ! (Convective) M11 Block

               u_nm = sum(lclu(i-1:i  ,j  ,k  )) / 2.0_WP
               u_np = sum(lclu(i  :i+1,j  ,k  )) / 2.0_WP
               v_nm = sum(lclv(i-1:i  ,j  ,k  )) / 2.0_WP
               v_np = sum(lclv(i-1:i  ,j+1,k  )) / 2.0_WP
               w_nm = sum(lclw(i-1:i  ,j  ,k  )) / 2.0_WP
               w_np = sum(lclw(i-1:i  ,j  ,k+1)) / 2.0_WP

               vec(0,i,j,k) =  ((w_nm/4.0_WP * divx_w(0,i,j,k)) * lclu(i  ,j  ,k-1) &
                               +  (v_nm/4.0_WP * divx_v(0,i,j,k)) * lclu(i  ,j-1,k  ) &
                               +  (u_nm/2.0_WP * divx_u(0,i,j,k)) * lclu(i-1,j  ,k  ) &
                               +  (u_nm/2.0_WP * divx_u(0,i,j,k) + u_np/2.0_WP * divx_u(1,i,j,k) &
                               +   v_nm/4.0_WP * divx_v(0,i,j,k) + v_np/4.0_WP * divx_v(1,i,j,k) &
                               +   w_nm/4.0_WP * divx_w(0,i,j,k) + w_np/4.0_WP * divx_w(1,i,j,k)) * lclu(i,j,k) &
                               +  (u_np/2.0_WP * divx_u(1,i,j,k)) * lclu(i+1,j  ,k  ) &
                               +  (v_np/4.0_WP * divx_v(1,i,j,k)) * lclu(i  ,j+1,k  ) &
                               +  (w_np/4.0_WP * divx_w(1,i,j,k)) * lclu(i  ,j  ,k+1) )

               ! (Convective) M12 Block

               vec(0,i,j,k) =  vec(0,i,j,k) +  &
                            (divx_v(0,i,j,k) * sum(lclu(i,j-1:j  ,k)) * sum(lclv(i-1:i,j  ,k)) / 8.0_WP  &
                           +  divx_v(1,i,j,k) * sum(lclu(i,j  :j+1,k)) * sum(lclv(i-1:i,j+1,k)) / 8.0_WP  )

               ! (Convective) M13 Block

               vec(0,i,j,k) =  vec(0,i,j,k) + &
                            (divx_w(0,i,j,k) * sum(lclu(i,j,k-1:k  )) * sum(lclw(i-1:i,j,k  )) / 8.0_WP  &
                           +  divx_w(1,i,j,k) * sum(lclu(i,j,k  :k+1)) * sum(lclw(i-1:i,j,k+1)) / 8.0_WP  )

               vec(0,i,j,k) = vec(0,i,j,k) /dV
               sol(0,i,j,k) = 0.5_WP * duudx(0, ib, x)

               !!! i = 2

               x  = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               ! (Convective) M22 Block

               u_nm = sum(lclu(i  ,j-1:j  ,k  )) / 2.0_WP
               u_np = sum(lclu(i+1,j-1:j  ,k  )) / 2.0_WP
               v_nm = sum(lclv(i  ,j-1:j  ,k  )) / 2.0_WP
               v_np = sum(lclv(i  ,j  :j+1,k  )) / 2.0_WP
               w_nm = sum(lclw(i  ,j-1:j  ,k  )) / 2.0_WP
               w_np = sum(lclw(i  ,j-1:j  ,k+1)) / 2.0_WP

               vec(1,i,j,k)    =  ((w_nm/4.0_WP * divy_w(0,i,j,k)) * lclv(i  ,j  ,k-1) &
                               +  (v_nm/2.0_WP * divy_v(0,i,j,k)) * lclv(i  ,j-1,k  ) &
                               +  (u_nm/4.0_WP * divy_u(0,i,j,k)) * lclv(i-1,j  ,k  ) &
                               +  (u_nm/4.0_WP * divy_u(0,i,j,k) + u_np/4.0_WP * divy_u(1,i,j,k) &
                               +   v_nm/2.0_WP * divy_v(0,i,j,k) + v_np/2.0_WP * divy_v(1,i,j,k) &
                               +   w_nm/4.0_WP * divy_w(0,i,j,k) + w_np/4.0_WP * divy_w(1,i,j,k)) * lclv(i,j,k) &
                               +  (u_np/4.0_WP * divy_u(1,i,j,k)) * lclv(i+1,j  ,k  ) &
                               +  (v_np/2.0_WP * divy_v(1,i,j,k)) * lclv(i  ,j+1,k  ) &
                               +  (w_np/4.0_WP * divy_w(1,i,j,k)) * lclv(i  ,j  ,k+1) )

               ! (Convective) M21 Block

               vec(1,i,j,k) =  vec(1,i,j,k) + &
                           (divy_u(0,i,j,k) * sum(lclv(i-1:i  ,j,k)) * sum(lclu(i  ,j-1:j,k)) / 8.0_WP &
                          +  divy_u(1,i,j,k) * sum(lclv(i  :i+1,j,k)) * sum(lclu(i+1,j-1:j,k)) / 8.0_WP )

               ! (Convective) M23 Block

               vec(1,i,j,k) =  vec(1,i,j,k) + &
                            (divy_w(0,i,j,k) * sum(lclv(i,j,k-1:k  )) * sum(lclw(i,j-1:j,k  )) / 8.0_WP &
                           +  divy_w(1,i,j,k) * sum(lclv(i,j,k  :k+1)) * sum(lclw(i,j-1:j,k+1)) / 8.0_WP )

               vec(1,i,j,k) = vec(1,i,j,k) /dV
               sol(1,i,j,k) = 0.5_WP * duudx(1, ib, x)

               !!! i = 3

               x  = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! (Convective) M33 Block

               u_nm = sum(lclu(i  ,j  ,k-1:k  )) / 2.0_WP
               u_np = sum(lclu(i+1,j  ,k-1:k  )) / 2.0_WP
               v_nm = sum(lclv(i  ,j  ,k-1:k  )) / 2.0_WP
               v_np = sum(lclv(i  ,j+1,k-1:k  )) / 2.0_WP
               w_nm = sum(lclw(i  ,j  ,k-1:k  )) / 2.0_WP
               w_np = sum(lclw(i  ,j  ,k  :k+1)) / 2.0_WP

               vec(2,i,j,k)    = ((w_nm/2.0_WP * divz_w(0,i,j,k)) * lclw(i  ,j  ,k-1) &
                               +  (v_nm/4.0_WP * divz_v(0,i,j,k)) * lclw(i  ,j-1,k  ) &
                               +  (u_nm/4.0_WP * divz_u(0,i,j,k)) * lclw(i-1,j  ,k  ) &
                               +  (u_nm/4.0_WP * divz_u(0,i,j,k) + u_np/4.0_WP * divz_u(1,i,j,k) &
                               +   v_nm/4.0_WP * divz_v(0,i,j,k) + v_np/4.0_WP * divz_v(1,i,j,k) &
                               +   w_nm/2.0_WP * divz_w(0,i,j,k) + w_np/2.0_WP * divz_w(1,i,j,k)) * lclw(i,j,k) &
                               +  (u_np/4.0_WP * divz_u(1,i,j,k)) * lclw(i+1,j  ,k  ) &
                               +  (v_np/4.0_WP * divz_v(1,i,j,k)) * lclw(i  ,j+1,k  ) &
                               +  (w_np/2.0_WP * divz_w(1,i,j,k)) * lclw(i  ,j  ,k+1) )

               ! (Convective) M31 Block

               vec(2,i,j,k) =  vec(2,i,j,k) + &
                           (divz_u(0,i,j,k) * sum(lclw(i-1:i  ,j,k)) * sum(lclu(i  ,j,k-1:k)) / 8.0_WP &
                          +  divz_u(1,i,j,k) * sum(lclw(i  :i+1,j,k)) * sum(lclu(i+1,j,k-1:k)) / 8.0_WP )

               ! (Convective) M32 Block

               vec(2,i,j,k) =  vec(2,i,j,k) + &
                           (divz_v(0,i,j,k) * sum(lclw(i,j-1:j  ,k)) * sum(lclv(i,j  ,k-1:k)) / 8.0_WP &
                          +  divz_v(1,i,j,k) * sum(lclw(i,j  :j+1,k)) * sum(lclv(i,j+1,k-1:k)) / 8.0_WP )

               vec(2,i,j,k) = vec(2,i,j,k) /dV
               sol(2,i,j,k) = 0.5_WP * duudx(2, ib, x)

            end do
         end do
      end do

      ! packing

      call DMDAVecRestoreArrayF90(ltx%outer(1), ltx%L(1), ib%x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(2), ltx%L(2), ib%y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%outer(3), ltx%L(3), ib%z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine convective_grad

#undef __FUNCT__
#define __FUNCT__"verify_viscous_grad_of_phi"
   subroutine verify_viscous_grad_of_phi(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclphi
      PetscScalar, dimension(:,:,:), pointer :: gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx  , grady  , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(alpha => ib%alpha)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !  Viscous-corrected incremental pressure-gradient update

               !  x-component
               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               !  (Viscous) add diagonal terms  L11 * Gx_phi

               gradx_pres(i,j,k) =  alpha * &
                               ( divx_u(0,i,j,k) * gradx_x(0,i  ,j  ,k  )  *  &
                               ( gradx(0,i-1,j,k) * lclphi(i-2,j,k) + gradx(1,i-1,j,k) * lclphi(i-1,j,k))&
                               + divx_u(1,i,j,k) * gradx_x(1,i+1,j  ,k  )  *  &
                               ( gradx(0,i+1,j,k) * lclphi(i,j,k) + gradx(1,i+1,j,k) * lclphi(i+1,j,k)) &
                               + divx_v(0,i,j,k) * grady_x(0,i  ,j  ,k  )  *  &
                               ( gradx(0,i,j-1,k) * lclphi(i-1,j-1,k) + gradx(1,i,j-1,k) * lclphi(i,j-1,k))&
                               + divx_v(1,i,j,k) * grady_x(1,i  ,j+1,k  )  *  &
                               ( gradx(0,i,j+1,k) * lclphi(i-1,j+1,k) + gradx(1,i,j+1,k) * lclphi(i,j+1,k))&
                               + divx_w(0,i,j,k) * gradz_x(0,i  ,j  ,k  )  *  &
                               ( gradx(0,i,j,k-1) * lclphi(i-1,j,k-1) + gradx(1,i,j,k-1) * lclphi(i,j,k-1))&
                               + divx_w(1,i,j,k) * gradz_x(1,i  ,j  ,k+1)  *  &
                               ( gradx(0,i,j,k+1) * lclphi(i-1,j,k+1) + gradx(1,i,j,k+1) * lclphi(i,j,k+1))&
                               +(divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  )  &
                               + divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  )  &
                               + divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1)) &
                               *(gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i,j,k)) )

               ! add off-diagonal terms  L12 *  Gy_phi

               gradx_pres(i,j,k) = gradx_pres(i,j,k) + alpha *  &
                                 ( divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * &
                                 ( grady(0,i-1,j,k) * lclphi(i-1,j-1,k) + grady(1,i-1,j,k) * lclphi(i-1,j  ,k)) &
                                 +  gradx_y(1,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j  ,k))) &
                                 + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * &
                                 ( grady(0,i-1,j+1,k) * lclphi(i-1,j,k) + grady(1,i-1,j+1,k) * lclphi(i-1,j+1,k)) &
                                 +  gradx_y(1,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k) * lclphi(i,j,k) + grady(1,i,j+1,k) * lclphi(i,j+1,k))))


               ! add off-diagonal terms L13 * Gz_phi

               gradx_pres(i,j,k) = gradx_pres(i,j,k) + alpha *  &
                                 ( divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i-1,j,k) * lclphi(i-1,j,k-1) + gradz(1,i-1,j,k) * lclphi(i-1,j,k)) &
                                 + gradx_z(1,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k))) &
                                 + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * &
                                 ( gradz(0,i-1,j,k+1) * lclphi(i-1,j,k) + gradz(1,i-1,j,k+1) * lclphi(i-1,j,k+1)) &
                                 +  gradx_z(1,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j,k+1) * lclphi(i,j,k) + gradz(1,i,j,k+1) * lclphi(i,j,k+1))))

               vec(0,i,j,k) = gradx_pres(i,j,k)/dV
               sol(0,i,j,k) = alpha * viscous_grad(0, ib, x)


!!!            y-component
               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               ! (Viscous) add diagonal terms L22 * Gy_phi

               grady_pres(i,j,k) = alpha * &
                               ( divy_u(0,i,j,k) * gradx_y(0,i  ,j  ,k  ) * &
                               ( grady(0,i-1,j,k) * lclphi(i-1,j-1,k) + grady(1,i-1,j,k) * lclphi(i-1,j  ,k)) &
                               + divy_u(1,i,j,k) * gradx_y(1,i+1,j  ,k  ) * &
                               ( grady(0,i+1,j,k) * lclphi(i+1,j-1,k) + grady(1,i+1,j,k) * lclphi(i+1,j  ,k)) &
                               + divy_v(0,i,j,k) * grady_y(0,i  ,j  ,k  ) * &
                               ( grady(0,i,j-1,k) * lclphi(i,j-2,k) + grady(1,i,j-1,k) * lclphi(i,j-1,k)) &
                               + divy_v(1,i,j,k) * grady_y(1,i  ,j+1,k  ) * &
                               ( grady(0,i,j+1,k) * lclphi(i,j,k) + grady(1,i,j+1,k) * lclphi(i,j+1,k)) &
                               + divy_w(0,i,j,k) * gradz_y(0,i  ,j  ,k  ) * &
                               ( grady(0,i,j,k-1) * lclphi(i,j-1,k-1) + grady(1,i,j,k-1) * lclphi(i,j  ,k-1)) &
                               + divy_w(1,i,j,k) * gradz_y(1,i  ,j  ,k+1) * &
                               ( grady(0,i,j,k+1) * lclphi(i,j-1,k+1) + grady(1,i,j,k+1) * lclphi(i,j  ,k+1)) &
                               +(divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  )   &
                               + divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  )   &
                               + divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1))  &
                               *(grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j  ,k)))

               ! add off-diagonal terms L21 * Gx_phi

               grady_pres(i,j,k) = grady_pres(i,j,k) + alpha * &
                                 ( divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j-1,k) * lclphi(i-1,j-1,k) + gradx(1,i,j-1,k) * lclphi(i  ,j-1,k)) &
                                 +  grady_x(1,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i  ,j,k))) &
                                 + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j-1,k) * lclphi(i,j-1,k) + gradx(1,i+1,j-1,k) * lclphi(i+1,j-1,k)) &
                                 +  grady_x(1,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k) * lclphi(i,j,k) + gradx(1,i+1,j,k) * lclphi(i+1,j,k))))

               ! add off-diagonal terms L23 * Gz_phi

               grady_pres(i,j,k) = grady_pres(i,j,k) + alpha *  &
                                 ( divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j-1,k) * lclphi(i,j-1,k-1) + gradz(1,i,j-1,k) * lclphi(i,j-1,k  )) &
                                 +  grady_z(1,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k  )))&
                                 + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j-1,k+1) * lclphi(i,j-1,k) + gradz(1,i,j-1,k+1) * lclphi(i,j-1,k+1)) &
                                 +  grady_z(1,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j,k+1) * lclphi(i,j,k) + gradz(1,i,j,k+1) * lclphi(i,j,k+1))))

               vec(1,i,j,k) = grady_pres(i,j,k)/dV
               sol(1,i,j,k) = alpha * viscous_grad(1, ib, x)

!!!            z-component

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! (Viscous) add diagonal terms L33 * Gz_phi

               gradz_pres(i,j,k) =  alpha * &
                                 ( divz_u(0,i,j,k) * gradx_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i-1,j,k) * lclphi(i-1,j,k-1) + gradz(1,i-1,j,k) * lclphi(i-1,j,k  )) &
                                 + divz_u(1,i,j,k) * gradx_z(1,i+1,j  ,k  ) * &
                                 ( gradz(0,i+1,j,k) * lclphi(i+1,j,k-1) + gradz(1,i+1,j,k) * lclphi(i+1,j,k  )) &
                                 + divz_v(0,i,j,k) * grady_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j-1,k) * lclphi(i,j-1,k-1) + gradz(1,i,j-1,k) * lclphi(i,j-1,k  )) &
                                 + divz_v(1,i,j,k) * grady_z(1,i  ,j+1,k  ) * &
                                 ( gradz(0,i,j+1,k) * lclphi(i,j+1,k-1) + gradz(1,i,j+1,k) * lclphi(i,j+1,k  )) &
                                 + divz_w(0,i,j,k) * gradz_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j,k-1) * lclphi(i,j,k-2) + gradz(1,i,j,k-1) * lclphi(i,j,k-1)) &
                                 + divz_w(1,i,j,k) * gradz_z(1,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j,k+1) * lclphi(i,j,k) + gradz(1,i,j,k+1) * lclphi(i,j,k+1)) &
                                 +(divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  )   &
                                 + divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  )   &
                                 + divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1))  &
                                 *(gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k  )) )

               ! add off-diagonal terms L31 * Gx_phi

               gradz_pres(i,j,k) = gradz_pres(i,j,k) + alpha * &
                                 ( divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k-1) * lclphi(i-1,j,k-1) + gradx(1,i,j,k-1) * lclphi(i  ,j,k-1)) &
                                 +  gradz_x(1,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i  ,j,k))) &
                                 + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k-1) * lclphi(i,j,k-1) + gradx(1,i+1,j,k-1) * lclphi(i+1,j,k-1)) &
                                 +  gradz_x(1,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k) * lclphi(i,j,k) + gradx(1,i+1,j,k) * lclphi(i+1,j,k))))

               ! add off-diagonal terms L32 * Gy_phi

               gradz_pres(i,j,k) = gradz_pres(i,j,k) + alpha * &
                                 ( divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k-1) * lclphi(i,j-1,k-1) + grady(1,i,j,k-1) * lclphi(i,j  ,k-1)) &
                                 +  gradz_y(1,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j  ,k))) &
                                 + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k-1) * lclphi(i,j,k-1) + grady(1,i,j+1,k-1) * lclphi(i,j+1,k-1)) &
                                 +  gradz_y(1,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k) * lclphi(i,j,k) + grady(1,i,j+1,k) * lclphi(i,j+1,k))))

               vec(2,i,j,k) = gradz_pres(i,j,k)/dV
               sol(2,i,j,k) = alpha * viscous_grad(2, ib, x)


            end do
         end do
      end do


      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine verify_viscous_grad_of_phi


#undef __FUNCT__
#define __FUNCT__"verify_grad_of_scalar"
   subroutine verify_grad_of_scalar(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclphi
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: gradx  , grady  , gradz

      associate(alpha => ib%alpha)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !  x-component
               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               !  Gx_phi

               vec(0,i,j,k) = gradx(0,i,j,k) * lclphi(i-1,j,k) &
                            + gradx(1,i,j,k) * lclphi(i  ,j,k)

               sol(0,i,j,k) = gradient_x(0, ib, x)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !  y-component
               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               !  Gy_phi

               vec(1,i,j,k) = grady(0,i,j,k) * lclphi(i,j-1,k) &
                            + grady(1,i,j,k) * lclphi(i,j  ,k)

               sol(1,i,j,k) = gradient_y(0, ib, x)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !  z-component
               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               !  Gz_phi

               vec(2,i,j,k) = gradz(0,i,j,k) * lclphi(i,j,k-1) &
                            + gradz(1,i,j,k) * lclphi(i,j,k  )

               sol(2,i,j,k) = gradient_z(0, ib, x)

            end do
         end do
      end do


      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine verify_grad_of_scalar


#undef __FUNCT__
#define __FUNCT__"count_nnz"
   subroutine count_nnz(cols, numcols, rowstart, rowend, d_nnz, o_nnz, ierr)
      implicit none

      ! routine arguments
      integer :: ierr

      PetscInt :: i
      PetscInt :: rowstart, rowend, cols(2), numcols
      PetscInt, intent(out) :: d_nnz, o_nnz


      d_nnz = 0
      o_nnz = 0

      do i=1, numcols
         if (cols(i) .ge. rowstart .AND. cols(i) .lt. rowend) then
            d_nnz = d_nnz + 1
         else
            o_nnz = o_nnz + 1
         end if
      end do

      ierr = 0
      return

   end subroutine count_nnz


#undef __FUNCT__
#define __FUNCT__"assemble_zero_gradient"
   subroutine assemble_zero_gradient(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, pressure_localsize, local_index, u_localsize
      PetscInt :: p_localstart, p_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: cc_map
      PetscScalar, dimension(:,:,:), pointer :: lclphi, gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: gradx  , grady  , gradz

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell, ib%cc_map, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               !lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)
               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      do dimension=1, 3

         call VecGetOwnershipRange(ib%phi, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

         ! loop indexes per processor
         call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  cc_map(i,j,k) = global_lowerindex

                  global_lowerindex = global_lowerindex + 1

               end do
            end do
         end do

         ! pack and unpack to add bc conditions

         call DMDAVecRestoreArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)
         call DMLocalToLocalBegin(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
         call DMLocalToLocalEnd(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
         call DMDAVecRestoreArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)

         call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
         u_localsize = u_localend - u_localstart

         ! these arrays sizes has to be = size of the rows
         allocate(d_nnz_array(0:u_localsize - 1))
         allocate(o_nnz_array(0:u_localsize - 1))

         call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
         pressure_localsize = p_localend - p_localstart

         local_index = 0
         d_nnz_array = 0
         o_nnz_array = 0

         ! loop across every row (recall that size of matrix is uface x cc)
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq.1) then
                     cols(1) = NINT(cc_map(i-1,j,k))
                     cols(2) = NINT(cc_map(i,j,k))
                  else if (dimension .eq.2) then
                     cols(1) = NINT(cc_map(i,j-1,k))
                     cols(2) = NINT(cc_map(i,j,k))
                  else if (dimension .eq.3) then
                     cols(1) = NINT(cc_map(i,j,k-1))
                     cols(2) = NINT(cc_map(i,j,k))
                  end if

                  call count_nnz(cols, 2, p_localstart, p_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

                  local_index = local_index + 1

               end do
            end do
         end do

         call MatCreate(PETSC_COMM_WORLD, ib%G(dimension), ierr);IB_CHECK_PETSC(ierr)
         call MatSetSizes(ib%G(dimension), u_localsize, pressure_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         call MatSetFromOptions(ib%G(dimension), ierr);IB_CHECK_PETSC(ierr)
         call MatSeqAIJSetPreallocation(ib%G(dimension), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
         call MatMPIAIJSetPreallocation(ib%G(dimension), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

         deallocate(d_nnz_array)
         deallocate(o_nnz_array)

         local_index = 0

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  row(1) = local_index + u_localstart


                  if (dimension .eq.1) then

                     cols(1) = NINT(cc_map(i-1,j,k))
                     cols(2) = NINT(cc_map(i,j,k))

                     values(1) = gradx(0,i,j,k)
                     values(2) = gradx(1,i,j,k)

                  else if (dimension .eq.2) then

                     cols(1) = NINT(cc_map(i,j-1,k))
                     cols(2) = NINT(cc_map(i,j,k))

                     values(1) = grady(0,i,j,k)
                     values(2) = grady(1,i,j,k)

                  else if (dimension .eq.3) then

                     cols(1) = NINT(cc_map(i,j,k-1))
                     cols(2) = NINT(cc_map(i,j,k))

                     values(1) = gradz(0,i,j,k)
                     values(2) = gradz(1,i,j,k)
                  end if

                  call MatSetValues(ib%G(dimension), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

                  local_index = local_index + 1


               end do
            end do
         end do


         call MatAssemblyBegin(ib%G(dimension), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
         call MatAssemblyEnd(ib%G(dimension), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)


      end do

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr) ; IB_CHECK_PETSC(ierr)


      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 1, PETSC_NULL_OBJECT, ib%G, ib%cc_G, ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MatDestroy(ib%G(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call DMCompositeCreate(PETSC_COMM_WORLD, ib%packer, ierr); IB_CHECK_PETSC(ierr)
      do i=1, 3
         call DMCompositeAddDM(ib%packer, ltx%oface(i), ierr); IB_CHECK_PETSC(ierr)
      end do
      call DMCreateGlobalVector(ib%packer, ib%composite_gradient_pressure, ierr); IB_CHECK_PETSC(ierr)

      call MatMult(ib%cc_G, ib%phi, ib%composite_gradient_pressure, ierr);IB_CHECK_PETSC(ierr)

!      do i=1, 3
!         call DMCreateGlobalVector(ltx%oface(i), ib%grad_pres(i), ierr); IB_CHECK_PETSC(ierr)
!      end do

!      call DMCompositeGetAccessArray(ib%packer, ib%composite_gradient_pressure,   &
!      3, PETSC_NULL_INTEGER, ib%grad_pres, ierr)
!      IB_CHECK_PETSC(ierr)
!
!      do dimension=1, 3
!
!         if (dimension .eq. 1) then
!
!            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), gradx_pres, ierr) ; IB_CHECK_PETSC(ierr)
!
!            ! loop indexes per processor
!            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!            do k=t,t+p-1
!               do j=s,s+n-1
!                  do i=r,r+m-1
!
!                     x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
!
!                     vec(0,i,j,k) = gradx_pres(i,j,k)
!
!                     sol(0,i,j,k) = gradient_x(0, ib, x)
!
!                  end do
!               end do
!            end do
!
!         else if (dimension .eq. 2) then
!
!            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), grady_pres, ierr) ; IB_CHECK_PETSC(ierr)
!
!            ! loop indexes per processor
!            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!            do k=t,t+p-1
!               do j=s,s+n-1
!                  do i=r,r+m-1
!
!                     x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
!
!                     vec(1,i,j,k) = grady_pres(i,j,k)
!
!                     sol(1,i,j,k) = gradient_y(0, ib, x)
!
!                  end do
!               end do
!            end do
!
!         else if (dimension .eq. 3) then
!
!            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), gradz_pres, ierr) ; IB_CHECK_PETSC(ierr)
!
!            ! loop indexes per processor
!            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!            do k=t,t+p-1
!               do j=s,s+n-1
!                  do i=r,r+m-1
!
!                     x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
!
!                     vec(2,i,j,k) = gradz_pres(i,j,k)
!
!                     sol(2,i,j,k) = gradient_z(0, ib, x)
!
!                  end do
!               end do
!            end do
!
!         end if
!      end do

      call DMDestroy(ib%packer, ierr)

      ! packing

!      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%grad_pres(1), gradx_pres, ierr) ; IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grad_pres(2), grady_pres, ierr) ; IB_CHECK_PETSC(ierr)
!      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%grad_pres(3), gradz_pres, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
      call DMLocalToLocalEnd(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)


      ierr = 0
      return

   end subroutine assemble_zero_gradient


#undef __FUNCT__
#define __FUNCT__"verify_e111"
   subroutine verify_e111(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, u_localsize
      PetscInt :: p_localstart, p_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x

      dimension=1

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x uface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i-1,j,k))
               cols(2) = NINT(oface_map(i,j,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(1), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(1), p_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(1), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(1), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(1), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i-1,j,k))
               cols(2) = NINT(oface_map(i,j,k))

               values(1) = 2.0_WP/3.0_WP * gradx_x(0,i,j,k)
               values(2) = 2.0_WP/3.0_WP * gradx_x(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(1), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(1), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(1), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(1), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i-1), ib%ym(j), ib%zm(k) /)

               !vec(0,i,j,k) = 2.0_WP/3.0_WP * ( gradx_x(0,i,j,k) * lclu(i-1,j,k)  &
               !                               + gradx_x(1,i,j,k) * lclu(i,j,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 2.0_WP/3.0_WP * gradient_x(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_x, gradx_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e111


#undef __FUNCT__
#define __FUNCT__"verify_e112"
   subroutine verify_e112(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, v_localsize
      PetscInt :: p_localstart, p_localend, v_localstart, v_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map, Ay
      PetscScalar, dimension(:,:,:), pointer :: lclv, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=2

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Ay, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the v velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               lclv(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclv back to gbl(2) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_v, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), v_localstart, v_localend, ierr) ; IB_CHECK_PETSC(ierr)
      v_localsize = v_localend - v_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x vface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i-1,j  ,k))
               cols(2) = NINT(oface_map(i-1,j+1,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, v_localstart, v_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(2), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(2), p_localsize, v_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(2), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(2), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(2), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i-1,j,k)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i-1,j  ,k))
               cols(2) = NINT(oface_map(i-1,j+1,k))

               ! -1/3 dv/dy in grid of e11 which is really just the cell dV(i-1,j,k)
               values(1) =  1.0_WP/3.0_WP * Ay(i-1,j  ,k) /dV
               values(2) = -1.0_WP/3.0_WP * Ay(i-1,j+1,k) /dV

               call MatSetValues(ib%sub_one_gradient(2), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(2), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(2), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(2), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i-1,j,k)
               x = (/ ib%xm(i-1), ib%ym(j), ib%zm(k) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Ay(i-1,j,k) * lclv(i-1,j,k)  &
               !                                 + Ay(i-1,j+1,k) * lclv(i-1,j+1,k)) /dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Ay, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e112

#undef __FUNCT__
#define __FUNCT__"verify_e113"
   subroutine verify_e113(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, w_localsize
      PetscInt :: p_localstart, p_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map, Az
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=3

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the w velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclw back to gbl(3) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x wface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i-1,j,k  ))
               cols(2) = NINT(oface_map(i-1,j,k+1))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, w_localstart, w_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(3), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(3), p_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(3), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(3), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(3), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i-1,j,k)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i-1,j,k  ))
               cols(2) = NINT(oface_map(i-1,j,k+1))

               ! -1/3 dw/dz in grid of e11 which is really just the cell dV(i-1,j,k)
               values(1) =  1.0_WP/3.0_WP * Az(i-1,j,k  ) /dV
               values(2) = -1.0_WP/3.0_WP * Az(i-1,j,k+1) /dV

               call MatSetValues(ib%sub_one_gradient(3), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(3), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(3), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(3), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i-1,j,k)
               x = (/ ib%xm(i-1), ib%ym(j), ib%zm(k) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Az(i-1,j,k  ) * lclw(i-1,j,k  )  &
               !                                 + Az(i-1,j,k+1) * lclw(i-1,j,k+1)) /dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_z(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e113

#undef __FUNCT__
#define __FUNCT__"verify_e121"
   subroutine verify_e121(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, u_localsize
      PetscInt :: edge_localstart, edge_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, grady_x

      dimension=1

      ! the resulting vector has size edge(1) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x uface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(4), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(4), edge_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(4), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(4), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(4), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! 1/2 du/dy in grid e121 (grady_x already contains 0.5 multiplier)
               values(1) =   grady_x(0,i,j,k)
               values(2) =   grady_x(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(4), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(4), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(4), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(4), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%y(j), ib%zm(k) /)

               !vec(0,i,j,k) =  ( grady_x(0,i,j,k) * lclu(i,j-1,k)  &
               !                + grady_x(1,i,j,k) * lclu(i,j  ,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e121

#undef __FUNCT__
#define __FUNCT__"verify_e122"
   subroutine verify_e122(ib, ltx, uvw, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, v_localsize
      PetscInt :: edge_localstart, edge_localend, v_localstart, v_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclv, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, gradx_y

      dimension=2

      ! the resulting vector has size edge(1) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the v velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               lclv(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclv back to gbl(2) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_v, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), v_localstart, v_localend, ierr) ; IB_CHECK_PETSC(ierr)
      v_localsize = v_localend - v_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x vface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x vface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i-1,j,k))
               cols(2) = NINT(edge_map(i  ,j,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, v_localstart, v_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, v_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x vface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i-1,j,k))
               cols(2) = NINT(edge_map(i  ,j,k))

               ! 1/2 dv/dx in grid e122 (gradx_y already contains 0.5 multiplier)
               values(1) =   gradx_y(0,i,j,k)
               values(2) =   gradx_y(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%y(j), ib%zm(k) /)

               !vec(0,i,j,k) =  ( gradx_y(0,i,j,k) * lclv(i-1,j,k)  &
               !                + gradx_y(1,i,j,k) * lclv(i  ,j,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_x(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_y, gradx_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e122

#undef __FUNCT__
#define __FUNCT__"verify_e131"
   subroutine verify_e131(ib, ltx, uvw, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, u_localsize
      PetscInt :: edge_localstart, edge_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, gradz_x

      dimension=1

      ! the resulting vector has size edge(3) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x uface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i,j,k-1))
               cols(2) = NINT(edge_map(i,j,k  ))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i,j,k-1))
               cols(2) = NINT(edge_map(i,j,k  ))

               ! 1/2 du/dz in grid e131 (gradz_x already contains 0.5 multiplier)
               values(1) =   gradz_x(0,i,j,k)
               values(2) =   gradz_x(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%z(k) /)

               !vec(0,i,j,k) =  ( gradz_x(0,i,j,k) * lclu(i,j,k-1)  &
               !                + gradz_x(1,i,j,k) * lclu(i,j,k  ))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_z(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_x, gradz_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e131

#undef __FUNCT__
#define __FUNCT__"verify_e133"
   subroutine verify_e133(ib, ltx, uvw, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, w_localsize
      PetscInt :: edge_localstart, edge_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, gradx_z

      dimension=3

      ! the resulting vector has size edge(3) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the w velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclw back to gbl(3) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x uface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i-1,j,k))
               cols(2) = NINT(edge_map(i  ,j,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, w_localstart, w_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x wface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i-1,j,k))
               cols(2) = NINT(edge_map(i  ,j,k))

               ! 1/2 dw/dx in grid e133 (gradx_z already contains 0.5 multiplier)
               values(1) =   gradx_z(0,i,j,k)
               values(2) =   gradx_z(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%z(k) /)

               !vec(0,i,j,k) =  ( gradx_z(0,i,j,k) * lclw(i-1,j,k)  &
               !                + gradx_z(1,i,j,k) * lclw(i  ,j,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_x(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx_z, gradx_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e133

#undef __FUNCT__
#define __FUNCT__"verify_null_matrix"
   subroutine verify_null_matrix(ib, ltx, uvw, dimension, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV

      ! mat_index is the matrix index and dimension is the velocity its acting on.
      PetscInt :: dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: edge_localsize, local_index, w_localsize
      PetscInt :: edge_localstart, edge_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol


      ! the resulting vector has size edge(3) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


!      ! loop indexes per processor
!      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      ! initialize the w velocities for MMS test
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
!
!               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)
!
!            end do
!         end do
!      end do
!
!      ! put lclw back to gbl(3) and retrieve it back again with periodic bc
!
!      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
!      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)
!
!      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
!      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
!      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
!

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, PETSC_NULL_INTEGER, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, PETSC_NULL_INTEGER, 0,  PETSC_NULL_INTEGER, ierr);IB_CHECK_PETSC(ierr)

      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

!      ! Verify with MMS
!
!      call MatMult(ib%sub_one_gradient(6), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)
!
!      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)
!
!      ! loop indexes per processor
!      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
!
!      do k=t,t+p-1
!         do j=s,s+n-1
!            do i=r,r+m-1
!
!               x = (/ ib%x(i), ib%y(j), ib%zm(k) /)
!
!               vec(0,i,j,k) = num(i,j,k)
!
!               sol(0,i,j,k) = 0.0_WP
!
!            end do
!         end do
!      end do
!
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_null_matrix

#undef __FUNCT__
#define __FUNCT__"verify_e211"
   subroutine verify_e211(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, u_localsize
      PetscInt :: edge_localstart, edge_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, grady_x

      dimension=1

      ! the resulting vector has size edge(1) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x uface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(1), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(1), edge_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(1), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(1), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(1), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! 1/2 du/dy in grid e211 (grady_x already contains 0.5 multiplier)
               values(1) =   grady_x(0,i,j,k)
               values(2) =   grady_x(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(1), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(1), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(1), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(1), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%y(j), ib%zm(k) /)

               !vec(0,i,j,k) =  ( grady_x(0,i,j,k) * lclu(i,j-1,k)  &
               !                + grady_x(1,i,j,k) * lclu(i,j  ,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_x, grady_x, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e211

#undef __FUNCT__
#define __FUNCT__"verify_e221"
   subroutine verify_e221(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, cc_localsize, local_index, u_localsize
      PetscInt :: cc_localstart, cc_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: cc_map, Ax
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=1

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell, ib%cc_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Ax, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cc_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
      call DMLocalToLocalEnd(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%num, cc_localstart, cc_localend, ierr) ; IB_CHECK_PETSC(ierr)
      cc_localsize = cc_localend - cc_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x uface
      allocate(d_nnz_array(0:cc_localsize - 1))
      allocate(o_nnz_array(0:cc_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(cc_map(i  ,j-1,k))
               cols(2) = NINT(cc_map(i+1,j-1,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(4), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(4), cc_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(4), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(4), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(4), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j-1,k)
               row(1) = local_index + cc_localstart

               cols(1) = NINT(cc_map(i  ,j-1,k))
               cols(2) = NINT(cc_map(i+1,j-1,k))

               ! -1/3 du/dy in grid e221
               values(1) =   1.0_WP/3.0_WP * Ax(i  ,j-1,k)/dV
               values(2) =  -1.0_WP/3.0_WP * Ax(i+1,j-1,k)/dV

               call MatSetValues(ib%sub_one_gradient(4), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(4), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(4), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(4), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j-1,k)
               x = (/ ib%xm(i), ib%ym(j-1), ib%zm(k) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Ax(i  ,j-1,k) * lclu(i  ,j-1,k)  &
               !                                 + Ax(i+1,j-1,k) * lclu(i+1,j-1,k))/ dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_x(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%cc_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Ax, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e221

#undef __FUNCT__
#define __FUNCT__"verify_e222"
   subroutine verify_e222(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, v_localsize
      PetscInt :: p_localstart, p_localend, v_localstart, v_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map
      PetscScalar, dimension(:,:,:), pointer :: lclv, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, grady_y

      dimension=2

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the v velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               lclv(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclv back to gbl(2) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_v, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), v_localstart, v_localend, ierr) ; IB_CHECK_PETSC(ierr)
      v_localsize = v_localend - v_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x vface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i,j-1,k))
               cols(2) = NINT(oface_map(i,j  ,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, v_localstart, v_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(5), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(5), p_localsize, v_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(5), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(5), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(5), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j-1,k)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i,j-1,k))
               cols(2) = NINT(oface_map(i,j  ,k))

               ! 2/3 dv/dy in grid of e222 which is really just the cell dV(i,j-1,k)
               values(1) =  2.0_WP/3.0_WP * grady_y(0,i,j,k)
               values(2) =  2.0_WP/3.0_WP * grady_y(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(5), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(5), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(5), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(5), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j-1), ib%zm(k) /)

               !vec(0,i,j,k) = 2.0_WP/3.0_WP * (grady_y(0,i,j,k) * lclv(i,j-1,k)  &
               !                              + grady_y(1,i,j,k) * lclv(i,j  ,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 2.0_WP/3.0_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_y, grady_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e222

#undef __FUNCT__
#define __FUNCT__"verify_e223"
   subroutine verify_e223(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, w_localsize
      PetscInt :: p_localstart, p_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map, Az
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=3

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the w velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclw back to gbl(3) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x wface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i,j-1,k  ))
               cols(2) = NINT(oface_map(i,j-1,k+1))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, w_localstart, w_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(6), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(6), p_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(6), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(6), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(6), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j-1,k)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i,j-1,k  ))
               cols(2) = NINT(oface_map(i,j-1,k+1))

               ! -1/3 dw/dz in grid of e223 which is really just the cell dV(i,j-1,k)
               values(1) =  1.0_WP/3.0_WP * Az(i,j-1,k  ) /dV
               values(2) = -1.0_WP/3.0_WP * Az(i,j-1,k+1) /dV

               call MatSetValues(ib%sub_one_gradient(6), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(6), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(6), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(6), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j-1,k)
               x = (/ ib%xm(i), ib%ym(j-1), ib%zm(k) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Az(i,j-1,k  ) * lclw(i,j-1,k  )  &
               !                                 + Az(i,j-1,k+1) * lclw(i,j-1,k+1)) /dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_z(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Az, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e223

#undef __FUNCT__
#define __FUNCT__"verify_e232"
   subroutine verify_e232(ib, ltx, uvw, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, v_localsize
      PetscInt :: edge_localstart, edge_localend, v_localstart, v_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclv, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, gradz_y

      dimension=2

      ! the resulting vector has size edge(2) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the v velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               lclv(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclv back to gbl(2) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_v, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), v_localstart, v_localend, ierr) ; IB_CHECK_PETSC(ierr)
      v_localsize = v_localend - v_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge(2) x vface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x vface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i,j,k-1))
               cols(2) = NINT(edge_map(i,j,k  ))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, v_localstart, v_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, v_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x vface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i,j,k-1))
               cols(2) = NINT(edge_map(i,j,k  ))

               ! 1/2 dv/dz in grid of e232 (where 1/2 is factored inside gradz_y)
               values(1) =  gradz_y(0,i,j,k)
               values(2) =  gradz_y(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%z(k) /)

               !vec(0,i,j,k) = (gradz_y(0,i,j,k) * lclv(i,j,k-1)  &
               !              + gradz_y(1,i,j,k) * lclv(i,j,k  ))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_z(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_y, gradz_y, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e232

#undef __FUNCT__
#define __FUNCT__"verify_e233"
   subroutine verify_e233(ib, ltx, uvw, mat_index, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, edge_localsize, local_index, w_localsize
      PetscInt :: edge_localstart, edge_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, grady_z

      dimension=3

      ! the resulting vector has size edge(3) x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the w velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclw back to gbl(3) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               edge_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMLocalToLocalEnd(ltx%edge(dimension), ib%edge_map, INSERT_VALUES, ib%edge_map, ierr)
      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      ! these array sizes have to be = size of rows. which in this matrix is edge x uface
      allocate(d_nnz_array(0:edge_localsize - 1))
      allocate(o_nnz_array(0:edge_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is edge x uface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, w_localstart, w_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(mat_index), edge_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is edge x wface
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(1) = local_index + edge_localstart

               cols(1) = NINT(edge_map(i,j-1,k))
               cols(2) = NINT(edge_map(i,j  ,k))

               ! 1/2 dw/dy in grid e233 (grady_z already contains 0.5 multiplier)
               values(1) =   grady_z(0,i,j,k)
               values(2) =   grady_z(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%z(k) /)

               !vec(0,i,j,k) =  ( grady_z(0,i,j,k) * lclw(i,j-1,k)  &
               !                + grady_z(1,i,j,k) * lclw(i,j  ,k))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 0.5_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady_z, grady_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e233

#undef __FUNCT__
#define __FUNCT__"verify_e331"
   subroutine verify_e331(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, cc_localsize, local_index, u_localsize
      PetscInt :: cc_localstart, cc_localend, u_localstart, u_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: cc_map, Ax
      PetscScalar, dimension(:,:,:), pointer :: lclu, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=1

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%cell, ib%cc_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Ax, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the u velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

               lclu(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclu back to gbl(1) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_u, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_u, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_u, lclu, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cc_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
      call DMLocalToLocalEnd(ltx%cell, ib%cc_map, INSERT_VALUES, ib%cc_map, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%cc_map, cc_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), u_localstart, u_localend, ierr) ; IB_CHECK_PETSC(ierr)
      u_localsize = u_localend - u_localstart

      call VecGetOwnershipRange(ib%num, cc_localstart, cc_localend, ierr) ; IB_CHECK_PETSC(ierr)
      cc_localsize = cc_localend - cc_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x uface
      allocate(d_nnz_array(0:cc_localsize - 1))
      allocate(o_nnz_array(0:cc_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(cc_map(i  ,j,k-1))
               cols(2) = NINT(cc_map(i+1,j,k-1))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, u_localstart, u_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(7), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(7), cc_localsize, u_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(7), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(7), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(7), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x uface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k-1)
               row(1) = local_index + cc_localstart

               cols(1) = NINT(cc_map(i  ,j,k-1))
               cols(2) = NINT(cc_map(i+1,j,k-1))

               ! -1/3 du/dx in grid e331
               values(1) =   1.0_WP/3.0_WP * Ax(i  ,j,k-1)/dV
               values(2) =  -1.0_WP/3.0_WP * Ax(i+1,j,k-1)/dV

               call MatSetValues(ib%sub_one_gradient(7), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(7), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(7), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(7), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)
               x = (/ ib%xm(i), ib%ym(j), ib%zm(k-1) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Ax(i  ,j-1,k) * lclu(i  ,j,k-1)  &
               !                                 + Ax(i+1,j-1,k) * lclu(i+1,j,k-1))/ dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_x(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%cc_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Ax, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e331

#undef __FUNCT__
#define __FUNCT__"verify_e332"
   subroutine verify_e332(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, v_localsize
      PetscInt :: p_localstart, p_localend, v_localstart, v_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map, Ay
      PetscScalar, dimension(:,:,:), pointer :: lclv, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      dimension=2

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%area(dimension), Ay, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the v velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

               lclv(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclv back to gbl(2) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_v, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_v, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_v, lclv, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), v_localstart, v_localend, ierr) ; IB_CHECK_PETSC(ierr)
      v_localsize = v_localend - v_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x vface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i,j  ,k-1))
               cols(2) = NINT(oface_map(i,j+1,k-1))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, v_localstart, v_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(8), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(8), p_localsize, v_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(8), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(8), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(8), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x vface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k-1)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i,j  ,k-1))
               cols(2) = NINT(oface_map(i,j+1,k-1))

               ! -1/3 dv/dy in grid of e332 which is really just the cell dV(i,j,k-1)
               values(1) =  1.0_WP/3.0_WP * Ay(i,j  ,k-1) /dV
               values(2) = -1.0_WP/3.0_WP * Ay(i,j+1,k-1) /dV

               call MatSetValues(ib%sub_one_gradient(8), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(8), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(8), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(8), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k-1)
               x = (/ ib%xm(i), ib%ym(j), ib%zm(k-1) /)

               !vec(0,i,j,k) = -1.0_WP/3.0_WP * (- Ay(i-1,j,k) * lclv(i,j,k-1)  &
               !                                 + Ay(i-1,j+1,k) * lclv(i,j+1,k-1)) /dV

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = -1.0_WP/3.0_WP * gradient_y(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%area(dimension), Ay, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e332

#undef __FUNCT__
#define __FUNCT__"verify_e333"
   subroutine verify_e333(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, w_localsize
      PetscInt :: p_localstart, p_localend, w_localstart, w_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: oface_map
      PetscScalar, dimension(:,:,:), pointer :: lclw, num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, gradz_z

      dimension=3

      ! the resulting vector has size cc x 1
      call DMCreateGlobalVector(ltx%cell, ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%oface(dimension), ib%oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initialize the w velocities for MMS test
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

               lclw(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclw back to gbl(3) and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(dimension), ib%lclold_w, INSERT_VALUES, uvw%gbl(dimension), ierr)

      call DMGlobalToLocalBegin(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(dimension), uvw%gbl(dimension), INSERT_VALUES, ib%lclold_w, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%lclold_w, lclw, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               oface_map(i,j,k) = global_lowerindex

               global_lowerindex = global_lowerindex + 1

            end do
         end do
      end do

      ! pack and unpack to add bc conditions

      call DMDAVecRestoreArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)
      call DMLocalToLocalBegin(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMLocalToLocalEnd(ltx%oface(dimension), ib%oface_map, INSERT_VALUES, ib%oface_map, ierr)
      call DMDAVecGetArrayF90(ltx%oface(dimension), ib%oface_map, oface_map, ierr);IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), w_localstart, w_localend, ierr) ; IB_CHECK_PETSC(ierr)
      w_localsize = w_localend - w_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      ! these array sizes have to be = size of rows. which in this matrix is cc x wface
      allocate(d_nnz_array(0:p_localsize - 1))
      allocate(o_nnz_array(0:p_localsize - 1))


      local_index = 0
      d_nnz_array = 0
      o_nnz_array = 0

      ! loop across row indexes per processor, which in this matrix is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               cols(1) = NINT(oface_map(i,j,k-1))
               cols(2) = NINT(oface_map(i,j,k  ))

               ! local_index has size of rows, while start to end should be the column size.
               call count_nnz(cols, 2, w_localstart, w_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)

               local_index = local_index + 1

            end do
         end do
      end do

      call MatCreate(PETSC_COMM_WORLD, ib%sub_one_gradient(9), ierr);IB_CHECK_PETSC(ierr)
      call MatSetSizes(ib%sub_one_gradient(9), p_localsize, w_localsize, PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      call MatSetFromOptions(ib%sub_one_gradient(9), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_one_gradient(9), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_one_gradient(9), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

      deallocate(d_nnz_array)
      deallocate(o_nnz_array)

      local_index = 0

      ! loop across row indexes per processor, which in this case is cc x wface
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k-1)
               row(1) = local_index + p_localstart

               cols(1) = NINT(oface_map(i,j,k-1))
               cols(2) = NINT(oface_map(i,j,k  ))

               ! 2/3 dw/dz in grid of e333 which is really just the cell dV(i,j,k-1)
               values(1) =  2.0_WP/3.0_WP * gradz_z(0,i,j,k)
               values(2) =  2.0_WP/3.0_WP * gradz_z(1,i,j,k)

               call MatSetValues(ib%sub_one_gradient(9), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

               local_index = local_index + 1


            end do
         end do
      end do


      call MatAssemblyBegin(ib%sub_one_gradient(9), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_one_gradient(9), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      ! Verify with MMS

      call MatMult(ib%sub_one_gradient(9), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k-1)
               x = (/ ib%xm(i), ib%ym(j), ib%zm(k-1) /)

               !vec(0,i,j,k) = 2.0_WP/3.0_WP * ( gradz_z(0,i,j,k) * lclw(i,j,k-1)  &
               !                               + gradz_z(1,i,j,k) * lclw(i,j,k  ))

               vec(0,i,j,k) = num(i,j,k)

               sol(0,i,j,k) = 2.0_WP/3.0_WP * gradient_z(0, ib, x)

            end do
         end do
      end do

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%oface_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz_z, gradz_z, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_e333

#undef __FUNCT__
#define __FUNCT__"assemble_one_gradient"
   subroutine assemble_one_gradient(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt :: i

      call verify_null_matrix(ib, ltx, uvw, 3, 6, ierr)
      call verify_null_matrix(ib, ltx, uvw, 2, 8, ierr)
      call verify_e133(ib, ltx, uvw, 9, ierr)
      call verify_e131(ib, ltx, uvw, 7, ierr)
      call verify_e122(ib, ltx, uvw, 5, ierr)
      call verify_e121(ib, ltx, uvw, ierr)
      call verify_e113(ib, ltx, uvw, ierr)
      call verify_e112(ib, ltx, uvw, ierr)
      call verify_e111(ib, ltx, uvw, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_one_gradient, ib%one_gradient(1), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_one_gradient(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call verify_null_matrix(ib, ltx, uvw, 3, 3, ierr)
      call verify_null_matrix(ib, ltx, uvw, 1, 7, ierr)
      call verify_e233(ib, ltx, uvw, 9, ierr)
      call verify_e232(ib, ltx, uvw, 8, ierr)
      call verify_e223(ib, ltx, uvw, ierr)
      call verify_e222(ib, ltx, uvw, ierr)
      call verify_e221(ib, ltx, uvw, ierr)
      call verify_e211(ib, ltx, uvw, ierr)
      ! e212 (2) =  e122 (5)
      call verify_e122(ib, ltx, uvw, 2, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_one_gradient, ib%one_gradient(2), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_one_gradient(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call verify_null_matrix(ib, ltx, uvw, 2, 2, ierr)
      call verify_null_matrix(ib, ltx, uvw, 1, 4, ierr)
      call verify_e333(ib, ltx, uvw, ierr)
      call verify_e332(ib, ltx, uvw, ierr)
      call verify_e331(ib, ltx, uvw, ierr)
      ! e311 (1) = e131 (7)
      call verify_e131(ib, ltx, uvw, 1, ierr)
      ! e313 (3) = e133 (9)
      call verify_e133(ib, ltx, uvw, 3, ierr)
      ! e322 (5) = e232 (8)
      call verify_e232(ib, ltx, uvw, 5, ierr)
      ! e323 (6) = e233 (9)
      call verify_e233(ib, ltx, uvw, 6, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_one_gradient, ib%one_gradient(3), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_one_gradient(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 1, PETSC_NULL_OBJECT, ib%one_gradient, ib%full_one_gradient, ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MatDestroy(ib%one_gradient(i), ierr); IB_CHECK_PETSC(ierr)
      end do



!      call DMCompositeCreate(PETSC_COMM_WORLD, ib%packer, ierr); IB_CHECK_PETSC(ierr)
!      do i=1, 3
!         call DMCompositeAddDM(ib%packer, ltx%oface(i), ierr); IB_CHECK_PETSC(ierr)
!      end do
!      call DMCreateGlobalVector(ib%packer, ib%composite_gradient_pressure, ierr); IB_CHECK_PETSC(ierr)
!      do i=1, 3
!         call DMCreateGlobalVector(ltx%oface(i), ib%grad_pres(i), ierr); IB_CHECK_PETSC(ierr)
!      end do
!      call MatMult(ib%cc_G, ib%phi, ib%composite_gradient_pressure, ierr);IB_CHECK_PETSC(ierr)
!
!      call DMCompositeGetAccessArray(ib%packer, ib%composite_gradient_pressure,   &
!      3, PETSC_NULL_INTEGER, ib%grad_pres, ierr)
!      IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine assemble_one_gradient

#undef __FUNCT__
#define __FUNCT__"verify_div1"
   subroutine verify_div1(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, vel_localsize, e_localsize
      PetscInt :: p_localstart, p_localend, vel_localstart, vel_localend, e_localstart, e_localend
      PetscScalar, dimension(3) :: x
      PetscInt :: mat_index

      PetscScalar, dimension(:,:,:), pointer :: u, v, w, map, num
      PetscScalar, dimension(:,:,:), pointer :: lclphi, gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx  , divy  , divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx , grady , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! div_1

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_2

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_3

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      call DMDAGetGhostCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               u(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%edge(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%y(j), ib%zm(k) /)

               v(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%ym(j), ib%z(k) /)

               w(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      ! put all velocities back to global vector with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MYLocalToGlobalBegin(ltx%oface(i), uvw%lcl(i), INSERT_VALUES, uvw%gbl(i), ierr)
      end do

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      do dimension=1, 3

         call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         if (dimension .eq.1) then
            call DMCreateLocalVector(ltx%cell, ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%phi, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         else
            call DMCreateLocalVector(ltx%edge(dimension), ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%num, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         end if


         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  map(i,j,k) = global_lowerindex

                  global_lowerindex = global_lowerindex + 1

               end do
            end do
         end do

         ! pack and unpack to add bc conditions
         if (dimension .eq.1) then
            call DMDAVecRestoreArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)

         else
            call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
         end if

         call VecGetOwnershipRange(ib%num, e_localstart, e_localend, ierr) ; IB_CHECK_PETSC(ierr)
         e_localsize = e_localend - e_localstart

         call VecGetOwnershipRange(uvw%gbl(dimension), vel_localstart, vel_localend, ierr) ; IB_CHECK_PETSC(ierr)
         vel_localsize = vel_localend - vel_localstart

         call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
         p_localsize = p_localend - p_localstart

         ! these array sizes have to be = size of rows.
         allocate(d_nnz_array(0:vel_localsize - 1))
         allocate(o_nnz_array(0:vel_localsize - 1))

         local_index = 0
         d_nnz_array = 0
         o_nnz_array = 0

         ! loop across every row (recall that size of matrix is oface(i) x cc or oface(i) x edge(i))
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq.1) then
                     cols(1) = NINT(map(i-1,j,k))
                     cols(2) = NINT(map(i,j,k))
                     call count_nnz(cols, 2, p_localstart, p_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.2) then
                     cols(1) = NINT(map(i  ,j,k))
                     cols(2) = NINT(map(i+1,j,k))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.3) then
                     cols(1) = NINT(map(i  ,j,k))
                     cols(2) = NINT(map(i+1,j,k))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  end if


                  local_index = local_index + 1

               end do
            end do
         end do

         if (dimension .eq. 1) then
            mat_index = 1
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, p_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 2) then
            mat_index = 5
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 3) then
            mat_index = 9
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         end if

         call MatSetFromOptions(ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
         call MatSeqAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
         call MatMPIAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

         deallocate(d_nnz_array)
         deallocate(o_nnz_array)

         local_index = 0

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  row(1) = local_index + vel_localstart


                  if (dimension .eq.1) then

                     cols(1) = NINT(map(i-1,j,k))
                     cols(2) = NINT(map(i  ,j,k))

                     values(1) = divx_u(0,i,j,k)
                     values(2) = divx_u(1,i,j,k)

                  else if (dimension .eq.2) then

                     cols(1) = NINT(map(i  ,j,k))
                     cols(2) = NINT(map(i+1,j,k))

                     values(1) = divy_u(0,i,j,k)
                     values(2) = divy_u(1,i,j,k)

                  else if (dimension .eq.3) then

                     cols(1) = NINT(map(i  ,j,k))
                     cols(2) = NINT(map(i+1,j,k))

                     values(1) = divz_u(0,i,j,k)
                     values(2) = divz_u(1,i,j,k)
                  end if

                  call MatSetValues(ib%sub_two_divergence(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

                  local_index = local_index + 1


               end do
            end do
         end do


         call MatAssemblyBegin(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
         call MatAssemblyEnd(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

         call VecDestroy(ib%num, ierr)
         call VecDestroy(ib%map, ierr)

      end do

      do dimension=1, 3

         ! Verify with MMS
         if (dimension .eq. 1) then
            mat_index = 1
         else if (dimension .eq. 2) then
            mat_index = 5
         else if (dimension .eq. 3) then
            mat_index = 9
         end if

         call DMCreateGlobalVector(ltx%oface(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call MatMult(ib%sub_two_divergence(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call DMDAVecGetArrayF90(ltx%oface(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq. 1) then
                     dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))
                     x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
                  else if (dimension .eq. 2) then
                     dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))
                     x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
                  else if (dimension .eq. 3) then
                     dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))
                     x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
                  end if

                  vec(dimension-1,i,j,k) = num(i,j,k)/ dV
                  sol(dimension-1,i,j,k) = gradient_x(0, ib, x)


               end do
            end do
         end do
         call VecDestroy(ib%num, ierr);IB_CHECK_PETSC(ierr)
      end do

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine verify_div1

#undef __FUNCT__
#define __FUNCT__"verify_div2"
   subroutine verify_div2(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, vel_localsize, e_localsize
      PetscInt :: p_localstart, p_localend, vel_localstart, vel_localend, e_localstart, e_localend
      PetscScalar, dimension(3) :: x
      PetscInt :: mat_index

      PetscScalar, dimension(:,:,:), pointer :: u, v, w, map, num
      PetscScalar, dimension(:,:,:), pointer :: lclphi, gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx  , divy  , divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx , grady , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! div_1

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_2

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_3

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      call DMDAGetGhostCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%y(j), ib%zm(k) /)

               u(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               v(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%y(j), ib%z(k) /)

               w(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      ! put all velocities back to global vector with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MYLocalToGlobalBegin(ltx%oface(i), uvw%lcl(i), INSERT_VALUES, uvw%gbl(i), ierr)
      end do

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      do dimension=1, 3

         call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         if (dimension .eq.2) then
            call DMCreateLocalVector(ltx%cell, ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%phi, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         else
            call DMCreateLocalVector(ltx%edge(dimension), ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%num, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         end if


         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  map(i,j,k) = global_lowerindex

                  global_lowerindex = global_lowerindex + 1

               end do
            end do
         end do

         ! pack and unpack to add bc conditions
         if (dimension .eq. 2) then
            call DMDAVecRestoreArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)

         else
            call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
         end if

         call VecGetOwnershipRange(ib%num, e_localstart, e_localend, ierr) ; IB_CHECK_PETSC(ierr)
         e_localsize = e_localend - e_localstart

         call VecGetOwnershipRange(uvw%gbl(dimension), vel_localstart, vel_localend, ierr) ; IB_CHECK_PETSC(ierr)
         vel_localsize = vel_localend - vel_localstart

         call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
         p_localsize = p_localend - p_localstart

         ! these array sizes have to be = size of rows.
         allocate(d_nnz_array(0:vel_localsize - 1))
         allocate(o_nnz_array(0:vel_localsize - 1))

         local_index = 0
         d_nnz_array = 0
         o_nnz_array = 0

         ! loop across every row (recall that size of matrix is oface(i) x cc or oface(i) x edge(i))
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq.1) then
                     cols(1) = NINT(map(i,j  ,k))
                     cols(2) = NINT(map(i,j+1,k))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.2) then
                     cols(1) = NINT(map(i,j-1,k))
                     cols(2) = NINT(map(i,j  ,k))
                     call count_nnz(cols, 2, p_localstart, p_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.3) then
                     cols(1) = NINT(map(i,j  ,k))
                     cols(2) = NINT(map(i,j+1,k))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  end if


                  local_index = local_index + 1

               end do
            end do
         end do

         if (dimension .eq. 1) then
            mat_index = 1
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 2) then
            mat_index = 5
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, p_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 3) then
            mat_index = 9
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         end if

         call MatSetFromOptions(ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
         call MatSeqAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
         call MatMPIAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

         deallocate(d_nnz_array)
         deallocate(o_nnz_array)

         local_index = 0

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  row(1) = local_index + vel_localstart


                  if (dimension .eq.1) then

                     cols(1) = NINT(map(i,j  ,k))
                     cols(2) = NINT(map(i,j+1,k))

                     values(1) = divx_v(0,i,j,k)
                     values(2) = divx_v(1,i,j,k)

                  else if (dimension .eq.2) then

                     cols(1) = NINT(map(i,j-1,k))
                     cols(2) = NINT(map(i,j  ,k))

                     values(1) = divy_v(0,i,j,k)
                     values(2) = divy_v(1,i,j,k)

                  else if (dimension .eq.3) then

                     cols(1) = NINT(map(i,j  ,k))
                     cols(2) = NINT(map(i,j+1,k))

                     values(1) = divz_v(0,i,j,k)
                     values(2) = divz_v(1,i,j,k)
                  end if

                  call MatSetValues(ib%sub_two_divergence(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

                  local_index = local_index + 1


               end do
            end do
         end do


         call MatAssemblyBegin(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
         call MatAssemblyEnd(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

         call VecDestroy(ib%num, ierr)
         call VecDestroy(ib%map, ierr)

      end do

      do dimension=1, 3

         ! Verify with MMS
         if (dimension .eq. 1) then
            mat_index = 1
         else if (dimension .eq. 2) then
            mat_index = 5
         else if (dimension .eq. 3) then
            mat_index = 9
         end if

         call DMCreateGlobalVector(ltx%oface(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call MatMult(ib%sub_two_divergence(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call DMDAVecGetArrayF90(ltx%oface(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq. 1) then
                     dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))
                     x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
                  else if (dimension .eq. 2) then
                     dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))
                     x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
                  else if (dimension .eq. 3) then
                     dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))
                     x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
                  end if

                  vec(dimension-1,i,j,k) = num(i,j,k)/ dV

                  sol(dimension-1,i,j,k) = gradient_y(0, ib, x)

               end do
            end do
         end do
         call VecDestroy(ib%num, ierr);IB_CHECK_PETSC(ierr)
      end do

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine verify_div2

#undef __FUNCT__
#define __FUNCT__"verify_div3"
   subroutine verify_div3(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscInt, dimension(:), allocatable :: d_nnz_array, o_nnz_array
      PetscScalar :: dV, values(2)
      PetscInt :: row(1), cols(2), dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: global_lowerindex, p_localsize, local_index, vel_localsize, e_localsize
      PetscInt :: p_localstart, p_localend, vel_localstart, vel_localend, e_localstart, e_localend
      PetscScalar, dimension(3) :: x
      PetscInt :: mat_index

      PetscScalar, dimension(:,:,:), pointer :: u, v, w, map, num
      PetscScalar, dimension(:,:,:), pointer :: lclphi, gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx  , divy  , divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx , grady , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)


      ! div_1

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_2

      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      ! div_3

      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x = (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               lclphi(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      call DMDAGetGhostCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%ym(j), ib%z(k) /)

               u(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%y(j), ib%z(k) /)

               v(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! loop indexes per processor

      call DMDAGetGhostCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! initializing velocities and variables on faces

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%zm(k) /)

               w(i,j,k) =  sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL)

            end do
         end do
      end do

      ! put lclphi back to phi and retrieve it back again with periodic bc

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      ! put all velocities back to global vector with periodic bc

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MYLocalToGlobalBegin(ltx%oface(i), uvw%lcl(i), INSERT_VALUES, uvw%gbl(i), ierr)
      end do

      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)


      do dimension=1, 3

         call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         if (dimension .eq.3) then
            call DMCreateLocalVector(ltx%cell, ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%phi, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         else
            call DMCreateLocalVector(ltx%edge(dimension), ib%map, ierr);IB_CHECK_PETSC(ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call VecGetOwnershipRange(ib%num, global_lowerindex, PETSC_NULL_INTEGER, ierr) ; IB_CHECK_PETSC(ierr)
            ! loop indexes per processor
            call DMDAGetCorners(ltx%edge(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)
         end if


         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  map(i,j,k) = global_lowerindex

                  global_lowerindex = global_lowerindex + 1

               end do
            end do
         end do

         ! pack and unpack to add bc conditions
         if (dimension .eq. 3) then
            call DMDAVecRestoreArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%cell, ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%cell, ib%map, map, ierr);IB_CHECK_PETSC(ierr)

         else
            call DMDAVecRestoreArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
            call DMLocalToLocalBegin(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMLocalToLocalEnd(ltx%edge(dimension), ib%map, INSERT_VALUES, ib%map, ierr)
            call DMDAVecGetArrayF90(ltx%edge(dimension), ib%map, map, ierr);IB_CHECK_PETSC(ierr)
         end if

         call VecGetOwnershipRange(ib%num, e_localstart, e_localend, ierr) ; IB_CHECK_PETSC(ierr)
         e_localsize = e_localend - e_localstart

         call VecGetOwnershipRange(uvw%gbl(dimension), vel_localstart, vel_localend, ierr) ; IB_CHECK_PETSC(ierr)
         vel_localsize = vel_localend - vel_localstart

         call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
         p_localsize = p_localend - p_localstart

         ! these array sizes have to be = size of rows.
         allocate(d_nnz_array(0:vel_localsize - 1))
         allocate(o_nnz_array(0:vel_localsize - 1))

         local_index = 0
         d_nnz_array = 0
         o_nnz_array = 0

         ! loop across every row (recall that size of matrix is oface(i) x cc or oface(i) x edge(i))
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq.1) then
                     cols(1) = NINT(map(i,j,k ))
                     cols(2) = NINT(map(i,j,k+1))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.2) then
                     cols(1) = NINT(map(i,j,k  ))
                     cols(2) = NINT(map(i,j,k+1))
                     call count_nnz(cols, 2, e_localstart, e_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  else if (dimension .eq.3) then
                     cols(1) = NINT(map(i,j,k-1))
                     cols(2) = NINT(map(i,j,k  ))
                     call count_nnz(cols, 2, p_localstart, p_localend, d_nnz_array(local_index), o_nnz_array(local_index), ierr)
                  end if


                  local_index = local_index + 1

               end do
            end do
         end do

         if (dimension .eq. 1) then
            mat_index = 1
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 2) then
            mat_index = 5
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, e_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         else if (dimension .eq. 3) then
            mat_index = 9
            call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
            call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, p_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
         end if

         call MatSetFromOptions(ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
         call MatSeqAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, ierr);IB_CHECK_PETSC(ierr)
         call MatMPIAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, d_nnz_array, 0,  o_nnz_array, ierr);IB_CHECK_PETSC(ierr)

         deallocate(d_nnz_array)
         deallocate(o_nnz_array)

         local_index = 0

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  row(1) = local_index + vel_localstart


                  if (dimension .eq.1) then

                     cols(1) = NINT(map(i,j,k  ))
                     cols(2) = NINT(map(i,j,k+1))

                     values(1) = divx_w(0,i,j,k)
                     values(2) = divx_w(1,i,j,k)

                  else if (dimension .eq.2) then

                     cols(1) = NINT(map(i,j,k  ))
                     cols(2) = NINT(map(i,j,k+1))

                     values(1) = divy_w(0,i,j,k)
                     values(2) = divy_w(1,i,j,k)

                  else if (dimension .eq.3) then

                     cols(1) = NINT(map(i,j,k-1))
                     cols(2) = NINT(map(i,j,k  ))

                     values(1) = divz_w(0,i,j,k)
                     values(2) = divz_w(1,i,j,k)
                  end if

                  call MatSetValues(ib%sub_two_divergence(mat_index), 1, row, 2, cols, values, INSERT_VALUES, ierr);IB_CHECK_PETSC(ierr)

                  local_index = local_index + 1


               end do
            end do
         end do


         call MatAssemblyBegin(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
         call MatAssemblyEnd(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

         call VecDestroy(ib%num, ierr)
         call VecDestroy(ib%map, ierr)

      end do

      do dimension=1, 3

         ! Verify with MMS
         if (dimension .eq. 1) then
            mat_index = 1
         else if (dimension .eq. 2) then
            mat_index = 5
         else if (dimension .eq. 3) then
            mat_index = 9
         end if

         call DMCreateGlobalVector(ltx%oface(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call MatMult(ib%sub_two_divergence(mat_index), uvw%gbl(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

         call DMDAVecGetArrayF90(ltx%oface(dimension), ib%num, num, ierr) ; IB_CHECK_PETSC(ierr)

         ! loop indexes per processor
         call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  if (dimension .eq. 1) then
                     dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))
                     x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
                  else if (dimension .eq. 2) then
                     dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))
                     x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
                  else if (dimension .eq. 3) then
                     dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))
                     x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
                  end if

                  vec(dimension-1,i,j,k) = num(i,j,k)/ dV

                  sol(dimension-1,i,j,k) = gradient_z(0, ib, x)

               end do
            end do
         end do
         call VecDestroy(ib%num, ierr);IB_CHECK_PETSC(ierr)
      end do

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_u, divz_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_v, divz_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz_w, divz_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_u, divy_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_v, divy_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy_w, divy_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_u, divx_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_v, divx_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx_w, divx_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), w, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine verify_div3

#undef __FUNCT__
#define __FUNCT__"verify_null_matrix2"
   subroutine verify_null_matrix2(ib, ltx, uvw, dimension, mat_index, cc_col, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr
      logical, intent(in) :: cc_col

      PetscScalar :: dV

      ! mat_index is the matrix index and dimension is the velocity its acting on.
      PetscInt :: dimension, mat_index
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscInt :: edge_localsize, local_index, vel_localsize, p_localsize
      PetscInt :: edge_localstart, edge_localend, vel_localstart, vel_localend, p_localstart, p_localend
      PetscScalar, dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: edge_map
      PetscScalar, dimension(:,:,:), pointer :: num
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol


      ! the resulting vector has size edge x 1
      call DMCreateGlobalVector(ltx%edge(dimension), ib%num, ierr);IB_CHECK_PETSC(ierr)

      call DMCreateLocalVector(ltx%edge(dimension), ib%edge_map, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%edge(dimension), ib%edge_map, edge_map, ierr);IB_CHECK_PETSC(ierr)


      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      call VecGetOwnershipRange(uvw%gbl(dimension), vel_localstart, vel_localend, ierr) ; IB_CHECK_PETSC(ierr)
      vel_localsize = vel_localend - vel_localstart

      call VecGetOwnershipRange(ib%num, edge_localstart, edge_localend, ierr) ; IB_CHECK_PETSC(ierr)
      edge_localsize = edge_localend - edge_localstart

      call VecGetOwnershipRange(ib%phi, p_localstart, p_localend, ierr) ; IB_CHECK_PETSC(ierr)
      p_localsize = p_localend - p_localstart

      call MatCreate(PETSC_COMM_WORLD, ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
      if (cc_col) then
         call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, p_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      else
         call MatSetSizes(ib%sub_two_divergence(mat_index), vel_localsize, edge_localsize, &
            PETSC_DETERMINE, PETSC_DETERMINE, ierr);IB_CHECK_PETSC(ierr)
      end if

      call MatSetFromOptions(ib%sub_two_divergence(mat_index), ierr);IB_CHECK_PETSC(ierr)
      call MatSeqAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, PETSC_NULL_INTEGER, ierr);IB_CHECK_PETSC(ierr)
      call MatMPIAIJSetPreallocation(ib%sub_two_divergence(mat_index), 0, PETSC_NULL_INTEGER, 0,  PETSC_NULL_INTEGER, ierr)
      IB_CHECK_PETSC(ierr)

      call MatAssemblyBegin(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd(ib%sub_two_divergence(mat_index), MAT_FINAL_ASSEMBLY, ierr);IB_CHECK_PETSC(ierr)

      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%edge_map, ierr)

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)


      ierr = 0
      return

   end subroutine verify_null_matrix2

#undef __FUNCT__
#define __FUNCT__"assemble_two_divergence"
   subroutine assemble_two_divergence(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr
      logical :: cc_col

      PetscInt :: dimension
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar :: dV
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      PetscScalar, dimension(:,:,:), pointer :: gradx_pres, grady_pres, gradz_pres

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr)

      cc_col = .TRUE.
      call verify_null_matrix2(ib, ltx, uvw, 2, 4, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 7, cc_col, ierr)
      cc_col = .FALSE.
      call verify_null_matrix2(ib, ltx, uvw, 1, 2, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 1, 3, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 2, 6, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 8, cc_col, ierr)

      call verify_div1(ib, ltx, uvw, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_two_divergence, ib%two_divergence(1), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_two_divergence(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      cc_col = .TRUE.
      call verify_null_matrix2(ib, ltx, uvw, 1, 2, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 8, cc_col, ierr)
      cc_col = .FALSE.
      call verify_null_matrix2(ib, ltx, uvw, 1, 3, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 2, 4, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 2, 6, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 7, cc_col, ierr)

      call verify_div2(ib, ltx, uvw, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_two_divergence, ib%two_divergence(2), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_two_divergence(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      cc_col = .TRUE.
      call verify_null_matrix2(ib, ltx, uvw, 1, 3, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 2, 6, cc_col, ierr)
      cc_col = .FALSE.
      call verify_null_matrix2(ib, ltx, uvw, 1, 2, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 2, 4, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 7, cc_col, ierr)
      call verify_null_matrix2(ib, ltx, uvw, 3, 8, cc_col, ierr)

      call verify_div3(ib, ltx, uvw, ierr)

      call MatCreateNest(PETSC_COMM_WORLD, 3, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%sub_two_divergence, ib%two_divergence(3), ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 9
         call MatDestroy(ib%sub_two_divergence(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call MatCreateNest(PETSC_COMM_WORLD, 1, PETSC_NULL_OBJECT, 3, PETSC_NULL_OBJECT, ib%two_divergence, ib%full_two_divergence, ierr)
      IB_CHECK_PETSC(ierr)

      do i=1, 3
         call MatDestroy(ib%two_divergence(i), ierr); IB_CHECK_PETSC(ierr)
      end do


      call DMCompositeCreate(PETSC_COMM_WORLD, ib%packer, ierr); IB_CHECK_PETSC(ierr)

      call DMCompositeAddDM(ib%packer, ltx%cell, ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%oface(2), ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%oface(3), ierr); IB_CHECK_PETSC(ierr)

      call DMCompositeAddDM(ib%packer, ltx%oface(1), ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%cell, ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%oface(3), ierr); IB_CHECK_PETSC(ierr)

      call DMCompositeAddDM(ib%packer, ltx%oface(1), ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%oface(2), ierr); IB_CHECK_PETSC(ierr)
      call DMCompositeAddDM(ib%packer, ltx%cell, ierr); IB_CHECK_PETSC(ierr)

      call DMCreateGlobalVector(ib%packer, ib%ggp, ierr); IB_CHECK_PETSC(ierr)


      call assemble_zero_gradient(ib, ltx, uvw, ierr)
      call assemble_one_gradient(ib, ltx, uvw, ierr)

      call MatMult(ib%full_one_gradient, ib%composite_gradient_pressure, ib%ggp, ierr);IB_CHECK_PETSC(ierr)

      call VecDestroy(ib%composite_gradient_pressure, ierr)
      call DMDestroy(ib%packer, ierr)

      call DMCompositeCreate(PETSC_COMM_WORLD, ib%packer, ierr); IB_CHECK_PETSC(ierr)
      do i=1, 3
         call DMCompositeAddDM(ib%packer, ltx%oface(i), ierr); IB_CHECK_PETSC(ierr)
      end do
      call DMCreateGlobalVector(ib%packer, ib%dggp, ierr); IB_CHECK_PETSC(ierr)

      call MatMult(ib%full_two_divergence, ib%ggp, ib%dggp, ierr);IB_CHECK_PETSC(ierr)

      call VecDestroy(ib%ggp, ierr)

      do i=1, 3
         call DMCreateGlobalVector(ltx%oface(i), ib%grad_pres(i), ierr); IB_CHECK_PETSC(ierr)
      end do

      call DMCompositeGetAccessArray(ib%packer, ib%dggp, 3, PETSC_NULL_INTEGER, ib%grad_pres, ierr);IB_CHECK_PETSC(ierr)

      call VecZeroEntries(ib%vec, ierr)
      call VecZeroEntries(ib%sol, ierr)

      do dimension=1, 3

         if (dimension .eq. 1) then

            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), gradx_pres, ierr) ; IB_CHECK_PETSC(ierr)

            ! loop indexes per processor
            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

            do k=t,t+p-1
               do j=s,s+n-1
                  do i=r,r+m-1

                     dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))
                     x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)

                     vec(0,i,j,k) = gradx_pres(i,j,k)/dV

                     sol(0,i,j,k) = viscous_grad(0, ib, x) &
                                               + 1.0_WP/3.0_WP * (twoPi**3) / (ib%xL**3 * ib%yL**2 * ib%zL**2) &
                                               * (ib%yL**2 * ib%zL**2 + ib%xL**2 * (ib%yL**2 + ib%zL**2)) &
                                               * (cos(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL))

                  end do
               end do
            end do

         else if (dimension .eq. 2) then

            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), grady_pres, ierr) ; IB_CHECK_PETSC(ierr)

            ! loop indexes per processor
            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

            do k=t,t+p-1
               do j=s,s+n-1
                  do i=r,r+m-1

                     dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))
                     x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)

                     vec(1,i,j,k) = grady_pres(i,j,k)/dV

                     sol(1,i,j,k) = viscous_grad(1, ib, x) &
                                  - 1.0_WP/3.0_WP * (twoPi**3) / (ib%xL**2 * ib%yL**3 * ib%zL**2) &
                                  * (ib%yL**2 * ib%zL**2 + ib%xL**2 * (ib%yL**2 + ib%zL**2)) &
                                  * (sin(twoPi*x(1)/ib%xL) * sin(twoPi*x(2)/ib%yL) * cos(twoPi*x(3)/ib%zL))

                  end do
               end do
            end do

         else if (dimension .eq. 3) then

            call DMDAVecGetArrayF90(ltx%oface(dimension), ib%grad_pres(dimension), gradz_pres, ierr) ; IB_CHECK_PETSC(ierr)

            ! loop indexes per processor
            call DMDAGetCorners(ltx%oface(dimension), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

            do k=t,t+p-1
               do j=s,s+n-1
                  do i=r,r+m-1

                     dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))
                     x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)

                     vec(2,i,j,k) = gradz_pres(i,j,k)/dV

                     sol(2,i,j,k) = viscous_grad(2, ib, x) &
                                  - 1.0_WP/3.0_WP * (twoPi**3) / (ib%xL**2 * ib%yL**2 * ib%zL**3) &
                                  * (ib%yL**2 * ib%zL**2 + ib%xL**2 * (ib%yL**2 + ib%zL**2)) &
                                  * (sin(twoPi*x(1)/ib%xL) * cos(twoPi*x(2)/ib%yL) * sin(twoPi*x(3)/ib%zL))


                  end do
               end do
            end do

         end if
      end do

      call DMDestroy(ib%packer, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      ierr = 0
      return

   end subroutine assemble_two_divergence

end module discretizing

! vim: set ts=3 sw=3 sts=3:
