#include "config.h"

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscmatdef.h>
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
#  include <petsc/finclude/petscmatdef.h>
#  include <petsc/finclude/petsckspdef.h>
#endif

module ibpm_pressuring
   use ibpm_types
   use petscdmda
   use petscksp
   use exactsolution
   implicit none

contains

#undef __FUNCT__
#define __FUNCT__"find_phi"
   subroutine find_phi(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      MatNullSpace :: nullsp
      PetscScalar :: dV
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw, phi
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz

      associate(PetscLapcc => ib%PetscLapcc, cell => ltx%cell, solverLapcc => ib%solverLapcc )

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%cell, ib%phi, phi, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90( ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      if (ntime .eq. 0) then !!! must remove if not testing temporal

      ! creating matrix
      call DMCreateMatrix(cell, PetscLapcc, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! cc laplacian

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = dt * divz(0,i,j,k) * gradz(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = dt * divy(0,i,j,k) * grady(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = dt * divx(0,i,j,k) * gradx(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = dt * (divx(0,i,j,k) * gradx(1,i,j,k) + divx(1,i,j,k) * gradx(0,i+1,j  ,k  ) &
                           +  divy(0,i,j,k) * grady(1,i,j,k) + divy(1,i,j,k) * grady(0,i  ,j+1,k  ) &
                           +  divz(0,i,j,k) * gradz(1,i,j,k) + divz(1,i,j,k) * gradz(0,i  ,j  ,k+1))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = dt * divx(1,i,j,k) * gradx(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = dt * divy(1,i,j,k) * grady(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = dt * divz(1,i,j,k) * gradz(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscLapcc, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverLapcc, ierr) ; IB_CHECK_PETSC(ierr)
      call KSPSetType(solverLapcc, KSPCG, ierr)

      call KSPSetOperators(solverLapcc, PetscLapcc, PetscLapcc, ierr) ; IB_CHECK_PETSC(ierr)

      call MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_TRUE, 0, ib%nullvec, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatSetNullSpace(PetscLapcc, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatNullSpaceDestroy(nullsp, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverLapcc, ierr); IB_CHECK_PETSC(ierr)

!      else
!
!     call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!
      end if !!! must remove if not testing temporal

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)
               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! Divergence u*
               rhs(i,j,k) =  (divx(0,i,j,k) * lclu(i,j,k) + divx(1,i,j,k) * lclu(i+1,j,k) &
                          +   divy(0,i,j,k) * lclv(i,j,k) + divy(1,i,j,k) * lclv(i,j+1,k) &
                          +   divz(0,i,j,k) * lclw(i,j,k) + divz(1,i,j,k) * lclw(i,j,k+1))

               ! Div u*'s source term
               !rhs(i,j,k) = rhs(i,j,k) - dV * exp(-(time+dt)) * ccdiv_u(0, ib, x)

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverLapcc, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! delta_p
               phi(i,j,k) = ar2(i,j,k)

               ! solution
               sol(3,i,j,k) = exp(-(time+dt/2.0_WP)) * scalar(0, ib, x)

               !vec(3,i,j,k) = phi(i,j,k)

            end do
         end do
      end do

      ! packing
      call DMDAVecRestoreArrayF90(ltx%cell, ib%phi, phi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

!      ! Destroy after every iteration
!!      call MatDestroy(ib%PetscLapcc, ierr)
!      call VecDestroy(ib%num, ierr)
!!!     call VecDestroy(ib%bc, ierr)
!!!     call VecDestroy(ib%oldscalar, ierr)
!      call VecDestroy(ib%rhs, ierr)
!!      call KSPDestroy(ib%solverLapcc, ierr)

      end associate

      ierr = 0
      return

   end subroutine find_phi

#undef __FUNCT__
#define __FUNCT__"find_steady_state_initial_pressure"
   subroutine find_steady_state_initial_pressure(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      MatNullSpace :: nullsp
      PetscScalar :: dV
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw, pres
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL, lclIplusL

      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(PetscLapcc => ib%PetscLapcc, cell => ltx%cell, solverLapcc => ib%solverLapcc, &
                alpha => ib%alpha)

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90( ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      ! creating matrix
      call DMCreateMatrix(cell, PetscLapcc, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! cc laplacian

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = divz(0,i,j,k) * gradz(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = divy(0,i,j,k) * grady(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = divx(0,i,j,k) * gradx(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = (divx(0,i,j,k) * gradx(1,i,j,k) + divx(1,i,j,k) * gradx(0,i+1,j  ,k  ) &
                      +  divy(0,i,j,k) * grady(1,i,j,k) + divy(1,i,j,k) * grady(0,i  ,j+1,k  ) &
                      +  divz(0,i,j,k) * gradz(1,i,j,k) + divz(1,i,j,k) * gradz(0,i  ,j  ,k+1))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = divx(1,i,j,k) * gradx(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = divy(1,i,j,k) * grady(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = divz(1,i,j,k) * gradz(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscLapcc, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverLapcc, ierr) ; IB_CHECK_PETSC(ierr)
      call KSPSetType(solverLapcc, KSPCG, ierr)

      call KSPSetOperators(solverLapcc, PetscLapcc, PetscLapcc, ierr) ; IB_CHECK_PETSC(ierr)

      call MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_TRUE, 0, ib%nullvec, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatSetNullSpace(PetscLapcc, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatNullSpaceDestroy(nullsp, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverLapcc, ierr); IB_CHECK_PETSC(ierr)

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r1 component

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               ! (Viscous) add diagonal terms

               IplusL(0,i,j,k) = alpha * (divx_u(0,i,j,k) * gradx_x(0,i  ,j  ,k  )  * lclu(i-1,j  ,k  ) &
                                       +  divx_u(1,i,j,k) * gradx_x(1,i+1,j  ,k  )  * lclu(i+1,j  ,k  ) &
                                       +  divx_v(0,i,j,k) * grady_x(0,i  ,j  ,k  )  * lclu(i  ,j-1,k  ) &
                                       +  divx_v(1,i,j,k) * grady_x(1,i  ,j+1,k  )  * lclu(i  ,j+1,k  ) &
                                       +  divx_w(0,i,j,k) * gradz_x(0,i  ,j  ,k  )  * lclu(i  ,j  ,k-1) &
                                       +  divx_w(1,i,j,k) * gradz_x(1,i  ,j  ,k+1)  * lclu(i  ,j  ,k+1) &
                                       + (divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  )  &
                                       +  divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  )  &
                                       +  divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1)) &
                                       *  lclu(i,j,k))

               ! add off-diagonal terms L12 * v

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * &
                                (divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                                 +  gradx_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * lclv(i-1,j+1,k  ) &
                                                 +  gradx_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

               ! add off-diagonal terms L13 * w

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * &
                                (divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                                 +  gradx_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * lclw(i-1,j  ,k+1) &
                                                 +  gradx_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r2 component

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               ! (Viscous) add diagonal terms

               IplusL(1,i,j,k) = alpha * (divy_u(0,i,j,k) * gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                       +  divy_u(1,i,j,k) * gradx_y(1,i+1,j  ,k  ) * lclv(i+1,j  ,k  ) &
                                       +  divy_v(0,i,j,k) * grady_y(0,i  ,j  ,k  ) * lclv(i  ,j-1,k  ) &
                                       +  divy_v(1,i,j,k) * grady_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  ) &
                                       +  divy_w(0,i,j,k) * gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                       +  divy_w(1,i,j,k) * gradz_y(1,i  ,j  ,k+1) * lclv(i  ,j  ,k+1) &
                                       + (divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  )  &
                                       +  divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  )  &
                                       +  divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1)) &
                                       *  lclv(i,j,k))

               ! add off-diagonal terms  L21 * u

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * &
                                (divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * lclu(i  ,j-1,k  ) &
                                                 +  grady_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * lclu(i+1,j-1,k  ) &
                                                 +  grady_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms  L23 * w

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * &
                                (divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                                 +  grady_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * lclw(i  ,j-1,k+1) &
                                                 +  grady_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))


            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r3 component

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! (Viscous) add diagonal terms
               IplusL(2,i,j,k) = alpha * (divz_u(0,i,j,k) * gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                       +  divz_u(1,i,j,k) * gradx_z(1,i+1,j  ,k  ) * lclw(i+1,j  ,k  ) &
                                       +  divz_v(0,i,j,k) * grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                       +  divz_v(1,i,j,k) * grady_z(1,i  ,j+1,k  ) * lclw(i  ,j+1,k  ) &
                                       +  divz_w(0,i,j,k) * gradz_z(0,i  ,j  ,k  ) * lclw(i  ,j  ,k-1) &
                                       +  divz_w(1,i,j,k) * gradz_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1) &
                                       + (divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  )  &
                                       +  divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  )  &
                                       +  divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1)) &
                                       *  lclw(i,j,k))

               ! add off-diagonal terms  L31 * u

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * &
                                (divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * lclu(i  ,j  ,k-1) &
                                                 +  gradz_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * lclu(i+1,j  ,k-1) &
                                                 +  gradz_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms  L32 * v

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * &
                                (divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                                 +  gradz_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * lclv(i  ,j+1,k-1) &
                                                 +  gradz_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%cell3, ib%IplusL, INSERT_VALUES, ib%lclIplusL, ierr)
      call DMGlobalToLocalEnd(ltx%cell3, ib%IplusL, INSERT_VALUES, ib%lclIplusL, ierr)

      call DMDAVecGetArrayF90(ltx%cell3, ib%lclIplusL, lclIplusL, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)
               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! Divergence of 1/Re * Viscous_Lap(u_0)
               rhs(i,j,k) = divx(0,i,j,k) * lclIplusL(0,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i-1:i,j,k))) &
                          + divx(1,i,j,k) * lclIplusL(0,i+1,j  ,k  ) / (0.5_WP * sum(ib%dV(i:i+1,j,k))) &
                          + divy(0,i,j,k) * lclIplusL(1,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i,j-1:j,k))) &
                          + divy(1,i,j,k) * lclIplusL(1,i  ,j+1,k  ) / (0.5_WP * sum(ib%dV(i,j:j+1,k))) &
                          + divz(0,i,j,k) * lclIplusL(2,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i,j,k-1:k))) &
                          + divz(1,i,j,k) * lclIplusL(2,i  ,j  ,k+1) / (0.5_WP * sum(ib%dV(i,j,k:k+1)))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverLapcc, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! initial pressure that matches inital velocities
               pres(i,j,k) = ar2(i,j,k)

            end do
         end do
      end do

      ! packing

      call VecZeroEntries(ib%IplusL, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell3, ib%lclIplusL, lclIplusL, ierr);IB_CHECK_PETSC(ierr)
      call VecZeroEntries(ib%lclIplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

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

      ! Destroy after this routine ends
      call MatDestroy(ib%PetscLapcc, ierr)
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%rhs, ierr)
      call KSPDestroy(ib%solverLapcc, ierr)

      end associate

      ierr = 0
      return

   end subroutine find_steady_state_initial_pressure


#undef __FUNCT__
#define __FUNCT__"find_steady_state_final_pressure"
   subroutine find_steady_state_final_pressure(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      MatNullSpace :: nullsp
      PetscScalar :: dV
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw, pres
      PetscScalar, dimension(:,:,:), pointer :: u, v, w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL, lclIplusL

      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(PetscLapcc => ib%PetscLapcc, cell => ltx%cell, solverLapcc => ib%solverLapcc, &
                alpha => ib%alpha)

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90( ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      ! Destroy everything before it all begins
      call MatDestroy(ib%PetscLapcc, ierr)
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%rhs, ierr)
      call KSPDestroy(ib%solverLapcc, ierr)

      ! creating matrix
      call DMCreateMatrix(cell, PetscLapcc, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! cc laplacian

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = divz(0,i,j,k) * gradz(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = divy(0,i,j,k) * grady(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = divx(0,i,j,k) * gradx(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = (divx(0,i,j,k) * gradx(1,i,j,k) + divx(1,i,j,k) * gradx(0,i+1,j  ,k  ) &
                      +  divy(0,i,j,k) * grady(1,i,j,k) + divy(1,i,j,k) * grady(0,i  ,j+1,k  ) &
                      +  divz(0,i,j,k) * gradz(1,i,j,k) + divz(1,i,j,k) * gradz(0,i  ,j  ,k+1))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = divx(1,i,j,k) * gradx(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = divy(1,i,j,k) * grady(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = divz(1,i,j,k) * gradz(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscLapcc, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscLapcc, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverLapcc, ierr) ; IB_CHECK_PETSC(ierr)
      call KSPSetType(solverLapcc, KSPCG, ierr)

      call KSPSetOperators(solverLapcc, PetscLapcc, PetscLapcc, ierr) ; IB_CHECK_PETSC(ierr)

      call MatNullSpaceCreate(PETSC_COMM_WORLD, PETSC_TRUE, 0, ib%nullvec, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatSetNullSpace(PetscLapcc, nullsp, ierr) ; IB_CHECK_PETSC(ierr)
      call MatNullSpaceDestroy(nullsp, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverLapcc, ierr); IB_CHECK_PETSC(ierr)

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r1 component

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               ! (Viscous) add diagonal terms

               IplusL(0,i,j,k) = alpha * (divx_u(0,i,j,k) * gradx_x(0,i  ,j  ,k  )  * lclu(i-1,j  ,k  ) &
                                       +  divx_u(1,i,j,k) * gradx_x(1,i+1,j  ,k  )  * lclu(i+1,j  ,k  ) &
                                       +  divx_v(0,i,j,k) * grady_x(0,i  ,j  ,k  )  * lclu(i  ,j-1,k  ) &
                                       +  divx_v(1,i,j,k) * grady_x(1,i  ,j+1,k  )  * lclu(i  ,j+1,k  ) &
                                       +  divx_w(0,i,j,k) * gradz_x(0,i  ,j  ,k  )  * lclu(i  ,j  ,k-1) &
                                       +  divx_w(1,i,j,k) * gradz_x(1,i  ,j  ,k+1)  * lclu(i  ,j  ,k+1) &
                                       + (divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  )  &
                                       +  divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  )  &
                                       +  divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1)) &
                                       *  lclu(i,j,k))

               ! add off-diagonal terms L12 * v

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * &
                                (divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                                 +  gradx_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * lclv(i-1,j+1,k  ) &
                                                 +  gradx_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

               ! add off-diagonal terms L13 * w

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * &
                                (divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                                 +  gradx_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * lclw(i-1,j  ,k+1) &
                                                 +  gradx_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r2 component

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               ! (Viscous) add diagonal terms

               IplusL(1,i,j,k) = alpha * (divy_u(0,i,j,k) * gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                       +  divy_u(1,i,j,k) * gradx_y(1,i+1,j  ,k  ) * lclv(i+1,j  ,k  ) &
                                       +  divy_v(0,i,j,k) * grady_y(0,i  ,j  ,k  ) * lclv(i  ,j-1,k  ) &
                                       +  divy_v(1,i,j,k) * grady_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  ) &
                                       +  divy_w(0,i,j,k) * gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                       +  divy_w(1,i,j,k) * gradz_y(1,i  ,j  ,k+1) * lclv(i  ,j  ,k+1) &
                                       + (divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  )  &
                                       +  divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  )  &
                                       +  divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1)) &
                                       *  lclv(i,j,k))

               ! add off-diagonal terms  L21 * u

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * &
                                (divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * lclu(i  ,j-1,k  ) &
                                                 +  grady_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * lclu(i+1,j-1,k  ) &
                                                 +  grady_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms  L23 * w

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * &
                                (divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                                 +  grady_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * lclw(i  ,j-1,k+1) &
                                                 +  grady_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r3 component

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! (Viscous) add diagonal terms
               IplusL(2,i,j,k) = alpha * (divz_u(0,i,j,k) * gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                       +  divz_u(1,i,j,k) * gradx_z(1,i+1,j  ,k  ) * lclw(i+1,j  ,k  ) &
                                       +  divz_v(0,i,j,k) * grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                       +  divz_v(1,i,j,k) * grady_z(1,i  ,j+1,k  ) * lclw(i  ,j+1,k  ) &
                                       +  divz_w(0,i,j,k) * gradz_z(0,i  ,j  ,k  ) * lclw(i  ,j  ,k-1) &
                                       +  divz_w(1,i,j,k) * gradz_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1) &
                                       + (divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  )  &
                                       +  divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  )  &
                                       +  divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1)) &
                                       *  lclw(i,j,k))

               ! add off-diagonal terms  L31 * u

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * &
                                (divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * lclu(i  ,j  ,k-1) &
                                                 +  gradz_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * lclu(i+1,j  ,k-1) &
                                                 +  gradz_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms  L32 * v

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * &
                                (divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                                 +  gradz_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * lclv(i  ,j+1,k-1) &
                                                 +  gradz_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%cell3, ib%IplusL, INSERT_VALUES, ib%lclIplusL, ierr)
      call DMGlobalToLocalEnd(ltx%cell3, ib%IplusL, INSERT_VALUES, ib%lclIplusL, ierr)

      call DMDAVecGetArrayF90(ltx%cell3, ib%lclIplusL, lclIplusL, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)
               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! Divergence of 1/Re * Viscous_Lap(u_final)
               rhs(i,j,k) = divx(0,i,j,k) * lclIplusL(0,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i-1:i,j,k))) &
                          + divx(1,i,j,k) * lclIplusL(0,i+1,j  ,k  ) / (0.5_WP * sum(ib%dV(i:i+1,j,k))) &
                          + divy(0,i,j,k) * lclIplusL(1,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i,j-1:j,k))) &
                          + divy(1,i,j,k) * lclIplusL(1,i  ,j+1,k  ) / (0.5_WP * sum(ib%dV(i,j:j+1,k))) &
                          + divz(0,i,j,k) * lclIplusL(2,i  ,j  ,k  ) / (0.5_WP * sum(ib%dV(i,j,k-1:k))) &
                          + divz(1,i,j,k) * lclIplusL(2,i  ,j  ,k+1) / (0.5_WP * sum(ib%dV(i,j,k:k+1)))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverLapcc, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! initial pressure that matches inital velocities
               pres(i,j,k) = ar2(i,j,k)

               vec(3,i,j,k) = pres(i,j,k)

            end do
         end do
      end do

      ! packing

      call VecZeroEntries(ib%IplusL, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell3, ib%lclIplusL, lclIplusL, ierr);IB_CHECK_PETSC(ierr)
      call VecZeroEntries(ib%lclIplusL, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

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

      ! Destroy after this routine ends
      call MatDestroy(ib%PetscLapcc, ierr)
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%rhs, ierr)
      call KSPDestroy(ib%solverLapcc, ierr)

      end associate

      ierr = 0
      return

   end subroutine find_steady_state_final_pressure


end module ibpm_pressuring

! vim: set ts=3 sw=3 sts=3:
