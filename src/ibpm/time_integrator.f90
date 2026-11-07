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

module time_integrating
   use ibpm_types
   use petscdmda
   use petscksp
   use exactsolution
   use ibpm_pressuring
   use bicgstabing
   implicit none

   integer, parameter :: INCREMENTAL_UPDATE = 100
   integer, parameter :: VISCOUS_CORRECTED_UPDATE = 200

contains




#undef __FUNCT__
#define __FUNCT__"toy_cn"
   subroutine toy_cn(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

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

      PetscScalar, dimension(:,:,:), pointer :: lclpres
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL, vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz

      associate(PetscIminus => ib%PetscIminus, cell => ltx%cell, solver => ib%solver )

      ! unpacking
      call DMGlobalToLocalBegin(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr)

      if (ntime .eq. 0) then
      ! creating matrix
      call DMCreateMatrix(cell, PetscIminus, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! I - dt/2.0

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = -dt/2.0_WP * divz(0,i,j,k) * gradz(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = -dt /2.0_WP * divy(0,i,j,k) * grady(0,i,j,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = -dt/2.0_WP  * divx(0,i,j,k) * gradx(0,i,j,k)
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = dV - dt/2.0_WP  * (divx(0,i,j,k) * gradx(1,i,j,k) + divx(1,i,j,k) * gradx(0,i+1,j  ,k  ) &
                                        +  divy(0,i,j,k) * grady(1,i,j,k) + divy(1,i,j,k) * grady(0,i  ,j+1,k  ) &
                                        +  divz(0,i,j,k) * gradz(1,i,j,k) + divz(1,i,j,k) * gradz(0,i  ,j  ,k+1))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = -dt/2.0_WP  * divx(1,i,j,k) * gradx(1,i+1,j,k)
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = -dt/2.0_WP  * divy(1,i,j,k) * grady(1,i,j+1,k)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = -dt/2.0_WP  * divz(1,i,j,k) * gradz(1,i,j,k+1)
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscIminus, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscIminus, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscIminus, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solver, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solver, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(solver, PetscIminus, PetscIminus, ierr) ; IB_CHECK_PETSC(ierr)

      end if

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! Divergence u*
               rhs(i,j,k) =  dt/2.0_WP * divz(0,i,j,k) * gradz(0,i,j,k) * lclpres(i  ,j  ,k-1)&
                          +  dt/2.0_WP * divy(0,i,j,k) * grady(0,i,j,k) * lclpres(i  ,j-1,k  )&
                          +  dt/2.0_WP * divx(0,i,j,k) * gradx(0,i,j,k) * lclpres(i-1,j  ,k  )&
                          + (dV + dt/2.0_WP  * (divx(0,i,j,k) * gradx(1,i,j,k) + divx(1,i,j,k) * gradx(0,i+1,j  ,k  ) &
                                             +  divy(0,i,j,k) * grady(1,i,j,k) + divy(1,i,j,k) * grady(0,i  ,j+1,k  ) &
                                             +  divz(0,i,j,k) * gradz(1,i,j,k) + divz(1,i,j,k) * gradz(0,i  ,j  ,k+1))) &
                                             * lclpres(i,j,k) &
                          +  dt/2.0_WP * divx(1,i,j,k) * gradx(1,i+1,j,k) * lclpres(i+1,j  ,k  )&
                          +  dt/2.0_WP * divy(1,i,j,k) * grady(1,i,j+1,k) * lclpres(i  ,j+1,k  )&
                          +  dt/2.0_WP * divz(1,i,j,k) * gradz(1,i,j,k+1) * lclpres(i  ,j  ,k+1)

!!!             still no idea how to test temporal properly with mms
!               ! Div u*'s source term
!               rhs(i,j,k) = rhs(i,j,k) + dt/2.0_WP * dV *&
!                                                         ( (-exp(-(time+dt)) * laplacian(0,ib,x) &
!                                                            -exp(-(time+dt)) * scalar(0,ib,x) )&
!                                                           (-exp(-(time)) * laplacian(0,ib,x) &
!                                                            -exp(-(time)) * scalar(0,ib,x) ))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solver, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! numerical
               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               vec(3,i,j,k)   = ar2(i,j,k)
               lclpres(i,j,k) = ar2(i,j,k)
               sol(3,i,j,k)   = exp(-(time+dt)) * scalar(0,ib,x)

            end do
         end do
      end do


      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclpres, INSERT_VALUES, ib%pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

!      ! Destroy after every iteration
!      call MatDestroy(ib%PetscIminus, ierr)
!      call VecDestroy(ib%num, ierr)
!!     call VecDestroy(ib%bc, ierr)
!!     call VecDestroy(ib%oldscalar, ierr)
!      call VecDestroy(ib%rhs, ierr)
!      call KSPDestroy(ib%solver, ierr)

      end associate

      ierr = 0
      return

   end subroutine toy_cn

#undef __FUNCT__
#define __FUNCT__"backwardeuler_init"
   subroutine backwardeuler_init(ib, ltx, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

!!      KSP :: solver

      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7


      associate(PetscIplus => ib%PetscIplus, &
                cell => ltx%cell, solver => ib%solver )

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! creating matrix
      call DMCreateMatrix(cell, PetscIplus, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) =  1.0_WP + dt
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = 0.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1

               call MatSetValuesStencil(PetscIplus, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscIplus, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscIplus, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solver, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solver, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(solver, PetscIplus, PetscIplus, ierr) ; IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine backwardeuler_init

#undef __FUNCT__
#define __FUNCT__"backwardeuler_step"
   subroutine backwardeuler_step(ib, ltx, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer ::  ar2, temp2, sc, sol

      associate(PetscIplus => ib%PetscIplus, &
                cell => ltx%cell, solver => ib%solver, old_timestep => ib%old_timestep)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      if (ntime .eq. 0) then
         old_timestep = dt
      else if (dt .lt. old_timestep) then
         call VecDestroy(ib%num, ierr)
         call VecDestroy(ib%bc, ierr)
         call VecDestroy(ib%oldscalar, ierr)
         call VecDestroy(ib%rhs, ierr)
         call KSPDestroy(ib%solver, ierr)
         call backwardeuler_init(ib, ltx, ierr)
      end if

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%bc, temp2, ierr) ; IB_CHECK_PETSC(ierr)
!      call DMDAVecGetArrayF90(cell, ib%oldscalar, temp1, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%sc, sc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! old scalar value
!               temp1(i,j,k) = sc(i,j,k)

               ! source term & bc if any

               temp2(i,j,k) = 0.0_WP

            end do
         end do
      end do


!     call DMDAVecRestoreArrayF90(cell, ib%oldscalar, temp1, ierr)
      call DMDAVecRestoreArrayF90(cell, ib%bc, temp2, ierr)

!     call MatMultAdd(PetscIminus, ib%sc, ib%bc, ib%rhs, ierr)

      ! solver

      call KSPSolve(solver, ib%sc, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! solution

!!             sol(i,j,k) = exp(-time**2) * scalar(grid, x)
               sol(i,j,k) = exp(-(time+dt))

               ! numerical

               sc(i,j,k) = ar2(i,j,k)

               IB_ASSERT(abs(sc(i,j,k)) .gt. 1.0E5_WP,  'scalar value blew')

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%sol, sol, ierr)
      call DMDAVecRESTOREArrayF90(cell, ib%sc, sc, ierr)

      end associate

      ierr = 0

      return
   end subroutine backwardeuler_step

#undef __FUNCT__
#define __FUNCT__"invert_L11"
   subroutine invert_L11(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscScalar :: u_nm, v_nm, w_nm
      PetscScalar :: u_np, v_np, w_np
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: lclold_u, lclold_v, lclold_w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL, vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(PetscL11 => ib%PetscL11, cell => ltx%cell, solverL11 => ib%solverL11, &
                alpha => ib%alpha)

      ! unpacking (new velocities)
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking (old velocities)
      call DMGlobalToLocalBegin(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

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
      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr)

      if (ntime .eq. 0) then !!! must remove if not testing temporal
      ! creating matrix
      call DMCreateMatrix(cell, PetscL11, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! I + dt*M11

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               u_nm = sum(lclold_u(i-1:i  ,j  ,k  )) / 2.0_WP
               u_np = sum(lclold_u(i  :i+1,j  ,k  )) / 2.0_WP
               v_nm = sum(lclold_v(i-1:i  ,j  ,k  )) / 2.0_WP
               v_np = sum(lclold_v(i-1:i  ,j+1,k  )) / 2.0_WP
               w_nm = sum(lclold_w(i-1:i  ,j  ,k  )) / 2.0_WP
               w_np = sum(lclold_w(i-1:i  ,j  ,k+1)) / 2.0_WP

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_w(0,i,j,k) * gradz_x(0,i,j,k)
!!!               ! Convective term
!!!               val(l) =  val(l) + dt * (w_nm/4.0_WP * divx_w(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_v(0,i,j,k) * grady_x(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_nm/4.0_WP * divx_v(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_u(0,i,j,k) * gradx_x(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_nm/2.0_WP * divx_u(0,i,j,k))
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               ! Viscous term
               val(l) = dV - alpha * dt/2.0_WP * &
                        (divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  ) &
                      +  divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  ) &
                      +  divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1))
!!!               ! Convective term
!!!               val(l) = val(l) + dt * ( u_nm/2.0_WP * divx_u(0,i,j,k) + u_np/2.0_WP * divx_u(1,i,j,k) &
!!!                                      + v_nm/4.0_WP * divx_v(0,i,j,k) + v_np/4.0_WP * divx_v(1,i,j,k) &
!!!                                      + w_nm/4.0_WP * divx_w(0,i,j,k) + w_np/4.0_WP * divx_w(1,i,j,k) )

               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_u(1,i,j,k) * gradx_x(1,i+1,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_np/2.0_WP * divx_u(1,i,j,k))
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_v(1,i,j,k) * grady_x(1,i,j+1,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_np/4.0_WP * divx_v(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divx_w(1,i,j,k) * gradz_x(1,i,j,k+1)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (w_np/4.0_WP * divx_w(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscL11, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverL11, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverL11, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(solverL11, PetscL11, PetscL11, ierr) ; IB_CHECK_PETSC(ierr)

      end if !!! must remove if not testing temporal

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               x =  (/ ib%x(i),  ib%ym(j),  ib%zm(k) /)

               ! source term & bc if any
               rhs(i,j,k) = IplusL(0,i,j,k) !+  dt * dV *  (-exp(-(time+dt/2.0_WP)) * scalar(0, ib, x)     &
                                            !               -exp(-(time+dt/2.0_WP)) * div_lap_u(0, ib, x))

!               rhs(i,j,k) = rhs(i,j,k) +  dt * dV *  (exp(-(time)) * exp(-(time+dt)) * duudx(0, ib, x))/2.0_WP

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverL11, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! numerical

               lclu(i,j,k) = ar2(i,j,k)

            end do
         end do
      end do


      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      ! new velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ! old velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclold_u, INSERT_VALUES, ib%old_u, ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclold_v, INSERT_VALUES, ib%old_v, ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclold_w, INSERT_VALUES, ib%old_w, ierr)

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

!      ! Destroy after every iteration
!      call MatDestroy(ib%PetscL11, ierr)
!      call VecDestroy(ib%num, ierr)
!!     call VecDestroy(ib%bc, ierr)
!!     call VecDestroy(ib%oldscalar, ierr)
!      call VecDestroy(ib%rhs, ierr)
!      call KSPDestroy(ib%solverL11, ierr)

      end associate

      ierr = 0
      return

   end subroutine invert_L11

#undef __FUNCT__
#define __FUNCT__"invert_L22"
   subroutine invert_L22(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscScalar :: u_nm, v_nm, w_nm
      PetscScalar :: u_np, v_np, w_np
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: lclold_u, lclold_v, lclold_w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(PetscL22 => ib%PetscL22, cell => ltx%cell, solverL22 => ib%solverL22, &
                alpha => ib%alpha)

      ! unpacking (new velocities)
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking (old velocities)
      call DMGlobalToLocalBegin(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr) ; IB_CHECK_PETSC(ierr)

      if (ntime .eq. 0) then !!! must remove if not testing temporal

      ! creating matrix
      call DMCreateMatrix(cell, PetscL22, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! I + dt*M22

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               u_nm = sum(lclold_u(i  ,j-1:j  ,k  )) / 2.0_WP
               u_np = sum(lclold_u(i+1,j-1:j  ,k  )) / 2.0_WP
               v_nm = sum(lclold_v(i  ,j-1:j  ,k  )) / 2.0_WP
               v_np = sum(lclold_v(i  ,j  :j+1,k  )) / 2.0_WP
               w_nm = sum(lclold_w(i  ,j-1:j  ,k  )) / 2.0_WP
               w_np = sum(lclold_w(i  ,j-1:j  ,k+1)) / 2.0_WP

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_w(0,i,j,k) * gradz_y(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (w_nm/4.0_WP * divy_w(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_v(0,i,j,k) * grady_y(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_nm/2.0_WP * divy_v(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_u(0,i,j,k) * gradx_y(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_nm/4.0_WP * divy_u(0,i,j,k))
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               ! Viscous term
               val(l) = dV - alpha * dt/2.0_WP * &
                       (divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  ) &
                     +  divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  ) &
                     +  divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1))
!!!               ! Convective term
!!!               val(l) = val(l) + dt * ( u_nm/4.0_WP * divy_u(0,i,j,k) + u_np/4.0_WP * divy_u(1,i,j,k) &
!!!                                      + v_nm/2.0_WP * divy_v(0,i,j,k) + v_np/2.0_WP * divy_v(1,i,j,k) &
!!!                                      + w_nm/4.0_WP * divy_w(0,i,j,k) + w_np/4.0_WP * divy_w(1,i,j,k) )

               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_u(1,i,j,k) * gradx_y(1,i+1,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_np/4.0_WP * divy_u(1,i,j,k))
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_v(1,i,j,k) * grady_y(1,i,j+1,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_np/2.0_WP * divy_v(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divy_w(1,i,j,k) * gradz_y(1,i,j,k+1)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (w_np/4.0_WP * divy_w(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscL22, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL22, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL22, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverL22, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverL22, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(solverL22, PetscL22, PetscL22, ierr) ; IB_CHECK_PETSC(ierr)

      end if !!! must remove if not testing temporal

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               x =  (/ ib%xm(i),  ib%y(j),  ib%zm(k) /)

               ! (Viscous) off-diagonal terms dt/2 * L21 * u
               rhs(i,j,k) = IplusL(1,i,j,k) + alpha *  dt/2.0_WP * &
                           (divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * lclu(i  ,j-1,k  ) &
                                            +  grady_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                         +  divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * lclu(i+1,j-1,k  ) &
                                            +  grady_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

!!!               ! (Convective) off-diagonal terms dt/2 * d(v_n u_(n+1))/dx
!!!               rhs(i,j,k) = rhs(i,j,k) - dt * &
!!!                           (divy_u(0,i,j,k) * sum(lclold_v(i-1:i  ,j,k)) * sum(lclu(i  ,j-1:j,k)) / 8.0_WP &
!!!                          + divy_u(1,i,j,k) * sum(lclold_v(i  :i+1,j,k)) * sum(lclu(i+1,j-1:j,k)) / 8.0_WP )

!               ! source term & bc if any
!               rhs(i,j,k) = rhs(i,j,k) +  dt * dV *  (-exp(-(time+dt/2.0_WP)) * scalar(1, ib, x)    &
!                                                      -exp(-(time+dt/2.0_WP)) * div_lap_u(1, ib, x))
!
!               rhs(i,j,k) = rhs(i,j,k) +  dt * dV *  (exp(-(time)) * exp(-(time+dt)) * duudx(1, ib, x))/2.0_WP

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverL22, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! numerical

               lclv(i,j,k)  = ar2(i,j,k)

            end do
         end do
      end do

      ! packing new velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ! old velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclold_u, INSERT_VALUES, ib%old_u, ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclold_v, INSERT_VALUES, ib%old_v, ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclold_w, INSERT_VALUES, ib%old_w, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr)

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

!      ! Destroy after every iteration
!      call MatDestroy(ib%PetscL22, ierr)
!      call VecDestroy(ib%num, ierr)
!!     call VecDestroy(ib%bc, ierr)
!!     call VecDestroy(ib%oldscalar, ierr)
!      call VecDestroy(ib%rhs, ierr)
!      call KSPDestroy(ib%solverL22, ierr)

      end associate

      ierr = 0
      return

   end subroutine invert_L22

#undef __FUNCT__
#define __FUNCT__"invert_L33"
   subroutine invert_L33(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscScalar :: u_nm, v_nm, w_nm
      PetscScalar :: u_np, v_np, w_np
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: lclold_u, lclold_v, lclold_w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol, IplusL
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(PetscL33 => ib%PetscL33, cell => ltx%cell, solverL33 => ib%solverL33, &
                alpha => ib%alpha)

      ! unpacking (new velocities)
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking (old velocities)
      call DMGlobalToLocalBegin(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr) ; IB_CHECK_PETSC(ierr)

      if (ntime .eq. 0) then !!! must remove if not testing temporal

      ! creating matrix
      call DMCreateMatrix(cell, PetscL33, ierr);IB_CHECK_PETSC(ierr)

      ! initialize all vectors
      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%bc, ierr) ; IB_CHECK_PETSC(ierr)
!     call DMCreateGlobalVector(cell, ib%oldscalar, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! I + dt*M33

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               u_nm = sum(lclold_u(i  ,j  ,k-1:k  )) / 2.0_WP
               u_np = sum(lclold_u(i+1,j  ,k-1:k  )) / 2.0_WP
               v_nm = sum(lclold_v(i  ,j  ,k-1:k  )) / 2.0_WP
               v_np = sum(lclold_v(i  ,j+1,k-1:k  )) / 2.0_WP
               w_nm = sum(lclold_w(i  ,j  ,k-1:k  )) / 2.0_WP
               w_np = sum(lclold_w(i  ,j  ,k  :k+1)) / 2.0_WP

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_w(0,i,j,k) * gradz_z(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (w_nm/2.0_WP * divz_w(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_v(0,i,j,k) * grady_z(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_nm/4.0_WP * divz_v(0,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_u(0,i,j,k) * gradx_z(0,i,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_nm/4.0_WP * divz_u(0,i,j,k))
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               ! Viscous term
               val(l) = dV - alpha * dt/2.0_WP * &
                       (divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  ) &
                     +  divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  ) &
                     +  divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1))

!!!            ! Convective term
!!!               val(l) = val(l) + dt * ( u_nm/4.0_WP * divz_u(0,i,j,k) + u_np/4.0_WP * divz_u(1,i,j,k) &
!!!                                      + v_nm/4.0_WP * divz_v(0,i,j,k) + v_np/4.0_WP * divz_v(1,i,j,k) &
!!!                                      + w_nm/2.0_WP * divz_w(0,i,j,k) + w_np/2.0_WP * divz_w(1,i,j,k) )

               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_u(1,i,j,k) * gradx_z(1,i+1,j,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (u_np/4.0_WP * divz_u(1,i,j,k))
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_v(1,i,j,k) * grady_z(1,i,j+1,k)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (v_np/4.0_WP * divz_v(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               ! Viscous term
               val(l) = -alpha * dt/2.0_WP * divz_w(1,i,j,k) * gradz_z(1,i,j,k+1)
!!!               ! Convective term
!!!               val(l) = val(l) + dt * (w_np/2.0_WP * divz_w(1,i,j,k))
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1


               call MatSetValuesStencil(PetscL33, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(PetscL33, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (PetscL33, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

      ! set up solver
      call KSPCreate(PETSC_COMM_WORLD, solverL33, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetFromOptions(solverL33, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(solverL33, PetscL33, PetscL33, ierr) ; IB_CHECK_PETSC(ierr)

      end if  !!! must remove if not testing temporal

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%rhs, rhs, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               x =  (/ ib%xm(i),  ib%ym(j),  ib%z(k) /)

               ! (Viscous) add off-diagonal terms dt/2 * L31 * u

               rhs(i,j,k) = IplusL(2,i,j,k) + alpha * dt/2.0_WP * &
                           (divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * lclu(i  ,j  ,k-1) &
                                            +  gradz_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                          + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * lclu(i+1,j  ,k-1) &
                                            +  gradz_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! (Viscous) add off-diagonal terms dt/2 * L32 * v

               rhs(i,j,k) = rhs(i,j,k) + alpha *  dt/2.0_WP * &
                           (divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                            +  gradz_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                          + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * lclv(i  ,j+1,k-1) &
                                            +  gradz_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

!!!               ! (Convective) add off-diagonal terms dt/2 * d(w_n u_(n+1))/dx
!!!
!!!               rhs(i,j,k) = rhs(i,j,k) - dt &
!!!                          * (divz_u(0,i,j,k) * sum(lclold_w(i-1:i  ,j,k)) * sum(lclu(i  ,j,k-1:k)) / 8.0_WP &
!!!                          +  divz_u(1,i,j,k) * sum(lclold_w(i  :i+1,j,k)) * sum(lclu(i+1,j,k-1:k)) / 8.0_WP )
!!!
!!!               ! (Convective) add off-diagonal terms dt/2 * d(w_n v_(n+1))/dy
!!!
!!!               rhs(i,j,k) = rhs(i,j,k) - dt &
!!!                          * (divz_v(0,i,j,k) * sum(lclold_w(i,j-1:j  ,k)) * sum(lclv(i,j  ,k-1:k)) / 8.0_WP &
!!!                          +  divz_v(1,i,j,k) * sum(lclold_w(i,j  :j+1,k)) * sum(lclv(i,j+1,k-1:k)) / 8.0_WP )

!               ! source term & bc if any
!               rhs(i,j,k) = rhs(i,j,k) +  dt * dV *  (-exp(-(time+dt/2.0_WP)) * scalar(2, ib, x)    &
!                                                      -exp(-(time+dt/2.0_WP)) * div_lap_u(2, ib, x))
!
!               rhs(i,j,k) = rhs(i,j,k) +  dt * dV *  (exp(-(time)) * exp(-(time+dt)) * duudx(2, ib, x))/2.0_WP

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverL33, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! solution

               x =  (/ ib%xm(i),  ib%ym(j),  ib%z(k) /)

!              sol(2,i,j,k) =  exp(-(time+dt)) * scalar(2 ,ib, x)

               sol(2,i,j,k) =  (sin(x(2)) + cos(x(1)))* exp(-(time+dt)*alpha)

               ! numerical

               vec(2,i,j,k) = ar2(i,j,k)
               lclw(i,j,k)  = ar2(i,j,k)

            end do
         end do
      end do

      ! packing new velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ! old velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclold_u, INSERT_VALUES, ib%old_u, ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclold_v, INSERT_VALUES, ib%old_v, ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclold_w, INSERT_VALUES, ib%old_w, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr)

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

!      ! Destroy after every iteration
!      call MatDestroy(ib%PetscL33, ierr)
!      call VecDestroy(ib%num, ierr)
!!     call VecDestroy(ib%bc, ierr)
!!     call VecDestroy(ib%oldscalar, ierr)
!      call VecDestroy(ib%rhs, ierr)
!      call KSPDestroy(ib%solverL33, ierr)

      end associate

      ierr = 0
      return

   end subroutine invert_L33

#undef __FUNCT__
#define __FUNCT__"update_v"
   subroutine update_v(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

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

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: lclold_u, lclold_v, lclold_w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(cell => ltx%cell, alpha => ib%alpha)

      ! unpacking (new velocities)
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking (old velocities)
      call DMGlobalToLocalBegin(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               x =  (/ ib%xm(i),  ib%y(j),  ib%zm(k) /)


               ! (Viscous) add off-diagonal terms dt/2 * L23 * w

               lclv(i,j,k) = lclv(i,j,k) + alpha * dt/2.0_WP * &
                            (divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                             +  grady_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                           + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * lclw(i  ,j-1,k+1) &
                                             +  grady_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))/ dV

!!!               ! (Convective) add off-diagonal terms dt/2 * d(v_n w_(n+1))/dz
!!!
!!!               lclv(i,j,k) = lclv(i,j,k) - dt &
!!!                           * (divy_w(0,i,j,k) * sum(lclold_v(i,j,k-1:k  )) * sum(lclw(i,j-1:j,k  )) / 8.0_WP &
!!!                           +  divy_w(1,i,j,k) * sum(lclold_v(i,j,k  :k+1)) * sum(lclw(i,j-1:j,k+1)) / 8.0_WP ) /dV

               ! solution

!              sol(1,i,j,k) =  exp(-(time+dt)) * scalar(1 ,ib, x)

               sol(1,i,j,k) =  (sin(x(1)) + cos(x(3))) * exp(-(time+dt)*alpha)

               ! numerical

               vec(1,i,j,k) = lclv(i,j,k)

            end do
         end do
      end do

      ! packing new velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ! old velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclold_u, INSERT_VALUES, ib%old_u, ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclold_v, INSERT_VALUES, ib%old_v, ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclold_w, INSERT_VALUES, ib%old_w, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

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

   end subroutine update_v

#undef __FUNCT__
#define __FUNCT__"update_u"
   subroutine update_u(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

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

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: lclold_u, lclold_v, lclold_w
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(cell => ltx%cell, alpha => ib%alpha)

      ! unpacking (new velocities)
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      ! unpacking (old velocities)
      call DMGlobalToLocalBegin(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%old_u, INSERT_VALUES, ib%lclold_u, ierr)

      call DMGlobalToLocalBegin(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%old_v, INSERT_VALUES, ib%lclold_v, ierr)

      call DMGlobalToLocalBegin(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%old_w, INSERT_VALUES, ib%lclold_w, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecGetArrayF90(ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               x =  (/ ib%x(i),  ib%ym(j),  ib%zm(k) /)

               ! (Viscous) add off-diagonal terms dt/2 * L12 * v

               lclu(i,j,k) = lclu(i,j,k) + alpha * dt/2.0_WP * &
                            (divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                             +  gradx_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                           + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * lclv(i-1,j+1,k  ) &
                                             +  gradx_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  ))) /dV

               ! (Viscous) add off-diagonal terms dt/2 * L13 * w

               lclu(i,j,k) = lclu(i,j,k) + alpha * dt/2.0_WP * &
                            (divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                             +  gradx_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                           + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * lclw(i-1,j  ,k+1) &
                                             +  gradx_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1))) /dV

!!!               ! (Convective) add off-diagonal terms dt/2 * d(u_n v_(n+1))/dy
!!!
!!!               lclu(i,j,k) = lclu(i,j,k) - dt &
!!!                           * (divx_v(0,i,j,k) * sum(lclold_u(i,j-1:j  ,k)) * sum(lclv(i-1:i,j  ,k)) / 8.0_WP  &
!!!                           +  divx_v(1,i,j,k) * sum(lclold_u(i,j  :j+1,k)) * sum(lclv(i-1:i,j+1,k)) / 8.0_WP  ) /dV
!!!
!!!               ! (Convective) add off-diagonal terms dt/2 * d(u_n w_n(n+1))/dz
!!!
!!!               lclu(i,j,k) = lclu(i,j,k) - dt &
!!!                           * (divx_w(0,i,j,k) * sum(lclold_u(i,j,k-1:k  )) * sum(lclw(i-1:i,j,k  )) / 8.0_WP  &
!!!                           +  divx_w(1,i,j,k) * sum(lclold_u(i,j,k  :k+1)) * sum(lclw(i-1:i,j,k+1)) / 8.0_WP  ) /dV

               ! solution

!              sol(0,i,j,k) =  exp(-(time+dt)) * scalar(0 ,ib, x)

               sol(0,i,j,k) =  (sin(x(3)) + cos(x(2))) * exp(-(time+dt)*alpha)

               ! numerical

               vec(0,i,j,k) = lclu(i,j,k)

            end do
         end do
      end do

      ! packing new velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      ! old velocities
      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclold_u, lclold_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclold_v, lclold_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclold_w, lclold_w, ierr);IB_CHECK_PETSC(ierr)

      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclold_u, INSERT_VALUES, ib%old_u, ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclold_v, INSERT_VALUES, ib%old_v, ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclold_w, INSERT_VALUES, ib%old_w, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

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

   end subroutine update_u

#undef __FUNCT__
#define __FUNCT__"old_L"
   subroutine old_L(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscScalar :: u_nm, v_nm, w_nm
      PetscScalar :: u_np, v_np, w_np
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw, lclold_pres
      PetscScalar, dimension(:,:,:), pointer :: gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: IplusL
      PetscScalar, dimension(:,:,:,:), pointer :: divx_u, divx_v, divx_w
      PetscScalar, dimension(:,:,:,:), pointer :: divy_u, divy_v, divy_w
      PetscScalar, dimension(:,:,:,:), pointer :: divz_u, divz_v, divz_w
      PetscScalar, dimension(:,:,:,:), pointer :: gradx  , grady  , gradz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx_x, grady_y, gradz_z
      PetscScalar, dimension(:,:,:,:), pointer :: grady_x, gradx_y, gradz_x, gradx_z, grady_z, gradz_y

      associate(cell => ltx%cell, alpha => ib%alpha)

      ! copying variables of previous time-step
      call VecCopy(uvw%gbl(1), ib%old_u, ierr)
      call VecCopy(uvw%gbl(2), ib%old_v, ierr)
      call VecCopy(uvw%gbl(3), ib%old_w, ierr)
      call VecCopy(ib%pres, ib%old_pres, ierr)

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMGlobalToLocalBegin(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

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


      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               !!! r1 component

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               ! (Viscous) add diagonal terms

               IplusL(0,i,j,k) = alpha * dt * (divx_u(0,i,j,k) * gradx_x(0,i  ,j  ,k  )  * lclu(i-1,j  ,k  ) &
                                            +  divx_u(1,i,j,k) * gradx_x(1,i+1,j  ,k  )  * lclu(i+1,j  ,k  ) &
                                            +  divx_v(0,i,j,k) * grady_x(0,i  ,j  ,k  )  * lclu(i  ,j-1,k  ) &
                                            +  divx_v(1,i,j,k) * grady_x(1,i  ,j+1,k  )  * lclu(i  ,j+1,k  ) &
                                            +  divx_w(0,i,j,k) * gradz_x(0,i  ,j  ,k  )  * lclu(i  ,j  ,k-1) &
                                            +  divx_w(1,i,j,k) * gradz_x(1,i  ,j  ,k+1)  * lclu(i  ,j  ,k+1) &
                                            + (divx_u(0,i,j,k) * gradx_x(1,i,j,k) + divx_u(1,i,j,k) * gradx_x(0,i+1,j  ,k  )  &
                                            +  divx_v(0,i,j,k) * grady_x(1,i,j,k) + divx_v(1,i,j,k) * grady_x(0,i  ,j+1,k  )  &
                                            +  divx_w(0,i,j,k) * gradz_x(1,i,j,k) + divx_w(1,i,j,k) * gradz_x(0,i  ,j  ,k+1)) &
                                            *  lclu(i,j,k))

               ! add off-diagonal terms dt * L12 * v

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * dt * &
                                (divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                                 +  gradx_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * lclv(i-1,j+1,k  ) &
                                                 +  gradx_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

               ! add off-diagonal terms dt * L13 * w

               IplusL(0,i,j,k) = IplusL(0,i,j,k) + alpha * dt * &
                                (divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                                 +  gradx_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * lclw(i-1,j  ,k+1) &
                                                 +  gradx_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))

!!!               ! (Convective) M11 Block
!!!
!!!               u_nm = sum(lclu(i-1:i  ,j  ,k  )) / 2.0_WP
!!!               u_np = sum(lclu(i  :i+1,j  ,k  )) / 2.0_WP
!!!               v_nm = sum(lclv(i-1:i  ,j  ,k  )) / 2.0_WP
!!!               v_np = sum(lclv(i-1:i  ,j+1,k  )) / 2.0_WP
!!!               w_nm = sum(lclw(i-1:i  ,j  ,k  )) / 2.0_WP
!!!               w_np = sum(lclw(i-1:i  ,j  ,k+1)) / 2.0_WP
!!!
!!!               IplusL(0,i,j,k) =   IplusL(0,i,j,k) - dt &
!!!                               * ((w_nm/4.0_WP * divx_w(0,i,j,k)) * lclu(i  ,j  ,k-1) &
!!!                               +  (v_nm/4.0_WP * divx_v(0,i,j,k)) * lclu(i  ,j-1,k  ) &
!!!                               +  (u_nm/2.0_WP * divx_u(0,i,j,k)) * lclu(i-1,j  ,k  ) &
!!!                               +  (u_nm/2.0_WP * divx_u(0,i,j,k) + u_np/2.0_WP * divx_u(1,i,j,k) &
!!!                               +   v_nm/4.0_WP * divx_v(0,i,j,k) + v_np/4.0_WP * divx_v(1,i,j,k) &
!!!                               +   w_nm/4.0_WP * divx_w(0,i,j,k) + w_np/4.0_WP * divx_w(1,i,j,k)) * lclu(i,j,k) &
!!!                               +  (u_np/2.0_WP * divx_u(1,i,j,k)) * lclu(i+1,j  ,k  ) &
!!!                               +  (v_np/4.0_WP * divx_v(1,i,j,k)) * lclu(i  ,j+1,k  ) &
!!!                               +  (w_np/4.0_WP * divx_w(1,i,j,k)) * lclu(i  ,j  ,k+1) )
!!!
!!!               ! (Convective) M12 Block
!!!
!!!               IplusL(0,i,j,k) =  IplusL(0,i,j,k) - dt  &
!!!                           * (divx_v(0,i,j,k) * sum(lclu(i,j-1:j  ,k)) * sum(lclv(i-1:i,j  ,k)) / 8.0_WP  &
!!!                           +  divx_v(1,i,j,k) * sum(lclu(i,j  :j+1,k)) * sum(lclv(i-1:i,j+1,k)) / 8.0_WP  )
!!!
!!!               ! (Convective) M13 Block
!!!
!!!               IplusL(0,i,j,k) =  IplusL(0,i,j,k) - dt &
!!!                           * (divx_w(0,i,j,k) * sum(lclu(i,j,k-1:k  )) * sum(lclw(i-1:i,j,k  )) / 8.0_WP  &
!!!                           +  divx_w(1,i,j,k) * sum(lclu(i,j,k  :k+1)) * sum(lclw(i-1:i,j,k+1)) / 8.0_WP  )

               ! add pressure term

               IplusL(0,i,j,k) = IplusL(0,i,j,k) - dt * gradx_pres(i,j,k)

!!!            IplusL(0,i,j,k) = IplusL(0,i,j,k) - dt * dV * (gradx(0,i,j,k) * lclold_pres(i-1,j,k) &
!!!                                                        +  gradx(1,i,j,k) * lclold_pres(i  ,j,k))

!               ! pressure's source term
!               x = (/ ib%x(i), ib%ym(j), ib%zm(k) /)
!
!               IplusL(0,i,j,k) = IplusL(0,i,j,k) +  dt * dV * exp(-(time+dt/2.0_WP)) * gradient_x(0, ib, x)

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

               IplusL(1,i,j,k) = alpha * dt * (divy_u(0,i,j,k) * gradx_y(0,i  ,j  ,k  ) * lclv(i-1,j  ,k  ) &
                                            +  divy_u(1,i,j,k) * gradx_y(1,i+1,j  ,k  ) * lclv(i+1,j  ,k  ) &
                                            +  divy_v(0,i,j,k) * grady_y(0,i  ,j  ,k  ) * lclv(i  ,j-1,k  ) &
                                            +  divy_v(1,i,j,k) * grady_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  ) &
                                            +  divy_w(0,i,j,k) * gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                            +  divy_w(1,i,j,k) * gradz_y(1,i  ,j  ,k+1) * lclv(i  ,j  ,k+1) &
                                            + (divy_u(0,i,j,k) * gradx_y(1,i,j,k) + divy_u(1,i,j,k) * gradx_y(0,i+1,j  ,k  )  &
                                            +  divy_v(0,i,j,k) * grady_y(1,i,j,k) + divy_v(1,i,j,k) * grady_y(0,i  ,j+1,k  )  &
                                            +  divy_w(0,i,j,k) * gradz_y(1,i,j,k) + divy_w(1,i,j,k) * gradz_y(0,i  ,j  ,k+1)) &
                                            *  lclv(i,j,k))

               ! add off-diagonal terms dt * L21 * u

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * dt * &
                                (divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * lclu(i  ,j-1,k  ) &
                                                 +  grady_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * lclu(i+1,j-1,k  ) &
                                                 +  grady_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms dt * L23 * w

               IplusL(1,i,j,k) = IplusL(1,i,j,k) + alpha * dt * &
                                (divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                                 +  grady_z(1,i  ,j  ,k  ) * lclw(i  ,j  ,k  ))&
                               + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * lclw(i  ,j-1,k+1) &
                                                 +  grady_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1)))


!!!               ! (Convective) M22 Block
!!!
!!!               u_nm = sum(lclu(i  ,j-1:j  ,k  )) / 2.0_WP
!!!               u_np = sum(lclu(i+1,j-1:j  ,k  )) / 2.0_WP
!!!               v_nm = sum(lclv(i  ,j-1:j  ,k  )) / 2.0_WP
!!!               v_np = sum(lclv(i  ,j  :j+1,k  )) / 2.0_WP
!!!               w_nm = sum(lclw(i  ,j-1:j  ,k  )) / 2.0_WP
!!!               w_np = sum(lclw(i  ,j-1:j  ,k+1)) / 2.0_WP
!!!
!!!               IplusL(1,i,j,k) =   IplusL(1,i,j,k) - dt &
!!!                               * ((w_nm/4.0_WP * divy_w(0,i,j,k)) * lclv(i  ,j  ,k-1) &
!!!                               +  (v_nm/2.0_WP * divy_v(0,i,j,k)) * lclv(i  ,j-1,k  ) &
!!!                               +  (u_nm/4.0_WP * divy_u(0,i,j,k)) * lclv(i-1,j  ,k  ) &
!!!                               +  (u_nm/4.0_WP * divy_u(0,i,j,k) + u_np/4.0_WP * divy_u(1,i,j,k) &
!!!                               +   v_nm/2.0_WP * divy_v(0,i,j,k) + v_np/2.0_WP * divy_v(1,i,j,k) &
!!!                               +   w_nm/4.0_WP * divy_w(0,i,j,k) + w_np/4.0_WP * divy_w(1,i,j,k)) * lclv(i,j,k) &
!!!                               +  (u_np/4.0_WP * divy_u(1,i,j,k)) * lclv(i+1,j  ,k  ) &
!!!                               +  (v_np/2.0_WP * divy_v(1,i,j,k)) * lclv(i  ,j+1,k  ) &
!!!                               +  (w_np/4.0_WP * divy_w(1,i,j,k)) * lclv(i  ,j  ,k+1) )
!!!
!!!               ! (Convective) M21 Block
!!!
!!!               IplusL(1,i,j,k) =  IplusL(1,i,j,k) - dt &
!!!                          * (divy_u(0,i,j,k) * sum(lclv(i-1:i  ,j,k)) * sum(lclu(i  ,j-1:j,k)) / 8.0_WP &
!!!                          +  divy_u(1,i,j,k) * sum(lclv(i  :i+1,j,k)) * sum(lclu(i+1,j-1:j,k)) / 8.0_WP )
!!!
!!!               ! (Convective) M23 Block
!!!
!!!               IplusL(1,i,j,k) =  IplusL(1,i,j,k) - dt &
!!!                           * (divy_w(0,i,j,k) * sum(lclv(i,j,k-1:k  )) * sum(lclw(i,j-1:j,k  )) / 8.0_WP &
!!!                           +  divy_w(1,i,j,k) * sum(lclv(i,j,k  :k+1)) * sum(lclw(i,j-1:j,k+1)) / 8.0_WP )

               ! add pressure term

               IplusL(1,i,j,k) = IplusL(1,i,j,k) - dt * grady_pres(i,j,k)

!!!            IplusL(1,i,j,k) = IplusL(1,i,j,k) - dt * dV * (grady(0,i,j,k) * lclold_pres(i,j-1,k) &
!!!                                                        +  grady(1,i,j,k) * lclold_pres(i,j  ,k))

!               ! pressure's source term
!
!               x = (/ ib%xm(i), ib%y(j), ib%zm(k) /)
!
!               IplusL(1,i,j,k) = IplusL(1,i,j,k) +  dt * dV * exp(-(time+dt/2.0_WP)) * gradient_y(0, ib, x)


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
               IplusL(2,i,j,k) = alpha * dt * (divz_u(0,i,j,k) * gradx_z(0,i  ,j  ,k  ) * lclw(i-1,j  ,k  ) &
                                            +  divz_u(1,i,j,k) * gradx_z(1,i+1,j  ,k  ) * lclw(i+1,j  ,k  ) &
                                            +  divz_v(0,i,j,k) * grady_z(0,i  ,j  ,k  ) * lclw(i  ,j-1,k  ) &
                                            +  divz_v(1,i,j,k) * grady_z(1,i  ,j+1,k  ) * lclw(i  ,j+1,k  ) &
                                            +  divz_w(0,i,j,k) * gradz_z(0,i  ,j  ,k  ) * lclw(i  ,j  ,k-1) &
                                            +  divz_w(1,i,j,k) * gradz_z(1,i  ,j  ,k+1) * lclw(i  ,j  ,k+1) &
                                            + (divz_u(0,i,j,k) * gradx_z(1,i,j,k) + divz_u(1,i,j,k) * gradx_z(0,i+1,j  ,k  )  &
                                            +  divz_v(0,i,j,k) * grady_z(1,i,j,k) + divz_v(1,i,j,k) * grady_z(0,i  ,j+1,k  )  &
                                            +  divz_w(0,i,j,k) * gradz_z(1,i,j,k) + divz_w(1,i,j,k) * gradz_z(0,i  ,j  ,k+1)) &
                                            *  lclw(i,j,k))

               ! add off-diagonal terms dt * L31 * u

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * dt * &
                                (divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * lclu(i  ,j  ,k-1) &
                                                 +  gradz_x(1,i  ,j  ,k  ) * lclu(i  ,j  ,k  ))&
                               + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * lclu(i+1,j  ,k-1) &
                                                 +  gradz_x(1,i+1,j  ,k  ) * lclu(i+1,j  ,k  )))

               ! add off-diagonal terms dt * L32 * v

               IplusL(2,i,j,k) = IplusL(2,i,j,k) + alpha * dt * &
                                (divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * lclv(i  ,j  ,k-1) &
                                                 +  gradz_y(1,i  ,j  ,k  ) * lclv(i  ,j  ,k  ))&
                               + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * lclv(i  ,j+1,k-1) &
                                                 +  gradz_y(1,i  ,j+1,k  ) * lclv(i  ,j+1,k  )))

!!!               ! (Convective) M33 Block
!!!
!!!               u_nm = sum(lclu(i  ,j  ,k-1:k  )) / 2.0_WP
!!!               u_np = sum(lclu(i+1,j  ,k-1:k  )) / 2.0_WP
!!!               v_nm = sum(lclv(i  ,j  ,k-1:k  )) / 2.0_WP
!!!               v_np = sum(lclv(i  ,j+1,k-1:k  )) / 2.0_WP
!!!               w_nm = sum(lclw(i  ,j  ,k-1:k  )) / 2.0_WP
!!!               w_np = sum(lclw(i  ,j  ,k  :k+1)) / 2.0_WP
!!!
!!!               IplusL(2,i,j,k) =   IplusL(2,i,j,k) - dt &
!!!                               * ((w_nm/2.0_WP * divz_w(0,i,j,k)) * lclw(i  ,j  ,k-1) &
!!!                               +  (v_nm/4.0_WP * divz_v(0,i,j,k)) * lclw(i  ,j-1,k  ) &
!!!                               +  (u_nm/4.0_WP * divz_u(0,i,j,k)) * lclw(i-1,j  ,k  ) &
!!!                               +  (u_nm/4.0_WP * divz_u(0,i,j,k) + u_np/4.0_WP * divz_u(1,i,j,k) &
!!!                               +   v_nm/4.0_WP * divz_v(0,i,j,k) + v_np/4.0_WP * divz_v(1,i,j,k) &
!!!                               +   w_nm/2.0_WP * divz_w(0,i,j,k) + w_np/2.0_WP * divz_w(1,i,j,k)) * lclw(i,j,k) &
!!!                               +  (u_np/4.0_WP * divz_u(1,i,j,k)) * lclw(i+1,j  ,k  ) &
!!!                               +  (v_np/4.0_WP * divz_v(1,i,j,k)) * lclw(i  ,j+1,k  ) &
!!!                               +  (w_np/2.0_WP * divz_w(1,i,j,k)) * lclw(i  ,j  ,k+1) )
!!!
!!!               ! (Convective) M31 Block
!!!
!!!               IplusL(2,i,j,k) =  IplusL(2,i,j,k) - dt &
!!!                          * (divz_u(0,i,j,k) * sum(lclw(i-1:i  ,j,k)) * sum(lclu(i  ,j,k-1:k)) / 8.0_WP &
!!!                          +  divz_u(1,i,j,k) * sum(lclw(i  :i+1,j,k)) * sum(lclu(i+1,j,k-1:k)) / 8.0_WP )
!!!
!!!               ! (Convective) M32 Block
!!!
!!!               IplusL(2,i,j,k) =  IplusL(2,i,j,k) - dt &
!!!                          * (divz_v(0,i,j,k) * sum(lclw(i,j-1:j  ,k)) * sum(lclv(i,j  ,k-1:k)) / 8.0_WP &
!!!                          +  divz_v(1,i,j,k) * sum(lclw(i,j  :j+1,k)) * sum(lclv(i,j+1,k-1:k)) / 8.0_WP )

               ! add pressure term

               IplusL(2,i,j,k) = IplusL(2,i,j,k) - dt * gradz_pres(i,j,k)

!!!            IplusL(2,i,j,k) = IplusL(2,i,j,k) - dt * dV * (gradz(0,i,j,k) * lclold_pres(i,j,k-1) &
!!!                                                        +  gradz(1,i,j,k) * lclold_pres(i,j,k  ))

!               ! pressure's source term
!               x = (/ ib%xm(i), ib%ym(j), ib%z(k) /)
!
!               IplusL(2,i,j,k) = IplusL(2,i,j,k) +  dt * dV * exp(-(time+dt/2.0_WP)) * gradient_z(0, ib, x)

            end do
         end do
      end do


      ! packing
      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclold_pres, INSERT_VALUES, ib%old_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell3, ib%IplusL, IplusL, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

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

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine old_L

#undef __FUNCT__
#define __FUNCT__"update_intermediate_vel"
   subroutine update_intermediate_vel(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:), pointer :: old_u, old_v, old_w
      PetscScalar, dimension(:,:,:,:), pointer :: vec

      associate(cell => ltx%cell)

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do


      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%old_u, old_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%old_v, old_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%old_w, old_w, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               lclu(i,j,k) = lclu(i,j,k) + old_u(i,j,k)

               vec(0,i,j,k) = lclu(i,j,k)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               lclv(i,j,k) = lclv(i,j,k) + old_v(i,j,k)

               vec(1,i,j,k) = lclv(i,j,k)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               lclw(i,j,k) = lclw(i,j,k) + old_w(i,j,k)

               vec(2,i,j,k) = lclw(i,j,k)

            end do
         end do
      end do


      ! packing
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%old_u, old_u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%old_v, old_v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%old_w, old_w, ierr);IB_CHECK_PETSC(ierr)


      end associate

      ierr = 0
      return

   end subroutine update_intermediate_vel

#undef __FUNCT__
#define __FUNCT__"update_final_vel"
   subroutine update_final_vel(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      PetscScalar :: dV
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw, lclphi
      PetscScalar, dimension(:,:,:,:), pointer :: vec
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz

      associate(cell => ltx%cell)

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))
               lclu(i,j,k) = lclu(i,j,k) - dt * (gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i,j,k))

               vec(0,i,j,k) = lclu(i,j,k)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))
               lclv(i,j,k) = lclv(i,j,k) - dt * (grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j,k))

               vec(1,i,j,k) = lclv(i,j,k)

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))
               lclw(i,j,k) = lclw(i,j,k) - dt * (gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k))

               vec(2,i,j,k) = lclw(i,j,k)

            end do
         end do
      end do


      ! packing
      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      ! and packing
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      end associate

      ierr = 0
      return

   end subroutine update_final_vel

#undef __FUNCT__
#define __FUNCT__"update_final_pres"
   subroutine update_final_pres(ib, ltx, uvw, ierr)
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

      PetscScalar, dimension(:,:,:), pointer :: lclpres, lclold_pres, lclphi
      PetscScalar, dimension(:,:,:), pointer :: gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:,:), pointer :: vec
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
      call DMGlobalToLocalBegin(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalBegin(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)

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


      !  Viscous-corrected incremental pressure-gradient update

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

            !  x-component
               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

            !  G phi^{n+1}
               gradx_pres(i,j,k) = gradx_pres(i,j,k) + &
                                   dV * (gradx(0,i,j,k) * lclphi(i-1,j,k) &
                                      +  gradx(1,i,j,k) * lclphi(i  ,j,k))

               ! (Viscous) add diagonal terms -dt/2 * L11 * Gx_phi

               gradx_pres(i,j,k) = gradx_pres(i,j,k) - alpha * dt/2.0_WP * &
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

               ! add off-diagonal terms -dt/2 * L12 *  Gy_phi

               gradx_pres(i,j,k) = gradx_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divx_v(0,i,j,k) * (gradx_y(0,i  ,j  ,k  ) * &
                                 ( grady(0,i-1,j,k) * lclphi(i-1,j-1,k) + grady(1,i-1,j,k) * lclphi(i-1,j  ,k)) &
                                 +  gradx_y(1,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j  ,k))) &
                                 + divx_v(1,i,j,k) * (gradx_y(0,i  ,j+1,k  ) * &
                                 ( grady(0,i-1,j+1,k) * lclphi(i-1,j,k) + grady(1,i-1,j+1,k) * lclphi(i-1,j+1,k)) &
                                 +  gradx_y(1,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k) * lclphi(i,j,k) + grady(1,i,j+1,k) * lclphi(i,j+1,k))))


               ! add off-diagonal terms -dt/2 * L13 * Gz_phi

               gradx_pres(i,j,k) = gradx_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divx_w(0,i,j,k) * (gradx_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i-1,j,k) * lclphi(i-1,j,k-1) + gradz(1,i-1,j,k) * lclphi(i-1,j,k)) &
                                 + gradx_z(1,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k))) &
                                 + divx_w(1,i,j,k) * (gradx_z(0,i  ,j  ,k+1) * &
                                 ( gradz(0,i-1,j,k+1) * lclphi(i-1,j,k) + gradz(1,i-1,j,k+1) * lclphi(i-1,j,k+1)) &
                                 +  gradx_z(1,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j,k+1) * lclphi(i,j,k) + gradz(1,i,j,k+1) * lclphi(i,j,k+1))))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! y-component

               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               ! G phi^{n+1}
               grady_pres(i,j,k) = grady_pres(i,j,k) + &
                                   dV * (grady(0,i,j,k) * lclphi(i,j-1,k) &
                                      +  grady(1,i,j,k) * lclphi(i,j  ,k))

               ! (Viscous) add diagonal terms -dt/2 * L22 * Gy_phi

               grady_pres(i,j,k) = grady_pres(i,j,k) - alpha * dt/2.0_WP * &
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

               ! add off-diagonal terms -dt/2 * L21 * Gx_phi

               grady_pres(i,j,k) = grady_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divy_u(0,i,j,k) * (grady_x(0,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j-1,k) * lclphi(i-1,j-1,k) + gradx(1,i,j-1,k) * lclphi(i  ,j-1,k)) &
                                 +  grady_x(1,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i  ,j,k))) &
                                 + divy_u(1,i,j,k) * (grady_x(0,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j-1,k) * lclphi(i,j-1,k) + gradx(1,i+1,j-1,k) * lclphi(i+1,j-1,k)) &
                                 +  grady_x(1,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k) * lclphi(i,j,k) + gradx(1,i+1,j,k) * lclphi(i+1,j,k))))

               ! add off-diagonal terms -dt/2 * L23 * Gz_phi

               grady_pres(i,j,k) = grady_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divy_w(0,i,j,k) * (grady_z(0,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j-1,k) * lclphi(i,j-1,k-1) + gradz(1,i,j-1,k) * lclphi(i,j-1,k  )) &
                                 +  grady_z(1,i  ,j  ,k  ) * &
                                 ( gradz(0,i,j,k) * lclphi(i,j,k-1) + gradz(1,i,j,k) * lclphi(i,j,k  )))&
                                 + divy_w(1,i,j,k) * (grady_z(0,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j-1,k+1) * lclphi(i,j-1,k) + gradz(1,i,j-1,k+1) * lclphi(i,j-1,k+1)) &
                                 +  grady_z(1,i  ,j  ,k+1) * &
                                 ( gradz(0,i,j,k+1) * lclphi(i,j,k) + gradz(1,i,j,k+1) * lclphi(i,j,k+1))))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! z-component

               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               ! G phi^{n+1}
               gradz_pres(i,j,k) = gradz_pres(i,j,k) + &
                                   dV * (gradz(0,i,j,k) * lclphi(i,j,k-1) &
                                      +  gradz(1,i,j,k) * lclphi(i,j,k  ))

               ! (Viscous) add diagonal terms -dt/2 * L33 * Gz_phi

               gradz_pres(i,j,k) = gradz_pres(i,j,k) - alpha * dt/2.0_WP * &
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

               ! add off-diagonal terms -dt/2 * L31 * Gx_phi

               gradz_pres(i,j,k) = gradz_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divz_u(0,i,j,k) * (gradz_x(0,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k-1) * lclphi(i-1,j,k-1) + gradx(1,i,j,k-1) * lclphi(i  ,j,k-1)) &
                                 +  gradz_x(1,i  ,j  ,k  ) * &
                                 ( gradx(0,i,j,k) * lclphi(i-1,j,k) + gradx(1,i,j,k) * lclphi(i  ,j,k))) &
                                 + divz_u(1,i,j,k) * (gradz_x(0,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k-1) * lclphi(i,j,k-1) + gradx(1,i+1,j,k-1) * lclphi(i+1,j,k-1)) &
                                 +  gradz_x(1,i+1,j  ,k  ) * &
                                 ( gradx(0,i+1,j,k) * lclphi(i,j,k) + gradx(1,i+1,j,k) * lclphi(i+1,j,k))))

               ! add off-diagonal terms -dt/2 * L32 * Gy_phi

               gradz_pres(i,j,k) = gradz_pres(i,j,k) - alpha * dt/2.0_WP * &
                                 ( divz_v(0,i,j,k) * (gradz_y(0,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k-1) * lclphi(i,j-1,k-1) + grady(1,i,j,k-1) * lclphi(i,j  ,k-1)) &
                                 +  gradz_y(1,i  ,j  ,k  ) * &
                                 ( grady(0,i,j,k) * lclphi(i,j-1,k) + grady(1,i,j,k) * lclphi(i,j  ,k))) &
                                 + divz_v(1,i,j,k) * (gradz_y(0,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k-1) * lclphi(i,j,k-1) + grady(1,i,j+1,k-1) * lclphi(i,j+1,k-1)) &
                                 +  gradz_y(1,i  ,j+1,k  ) * &
                                 ( grady(0,i,j+1,k) * lclphi(i,j,k) + grady(1,i,j+1,k) * lclphi(i,j+1,k))))

            end do
         end do
      end do


      ! packing
      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclpres, INSERT_VALUES, ib%pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclold_pres, INSERT_VALUES, ib%old_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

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

   end subroutine update_final_pres

#undef __FUNCT__
#define __FUNCT__"update_orig_final_pres"
   subroutine update_orig_final_pres(ib, ltx, uvw, ierr)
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

      PetscScalar, dimension(:,:,:), pointer :: lclpres, lclold_pres, lclphi
      PetscScalar, dimension(:,:,:,:), pointer :: vec

      associate(alpha => ib%alpha)

      call DMGlobalToLocalBegin(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%phi, INSERT_VALUES, ib%lclphi, ierr)
      call DMGlobalToLocalBegin(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalBegin(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%old_pres, INSERT_VALUES, ib%lclold_pres, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

            !  Incremental pressure update (no viscous correction)

              lclpres(i,j,k) = lclpres(i,j,k) + lclphi(i,j,k)
              vec(3,i,j,k) = lclpres(i,j,k)

            end do
         end do
      end do

      ! packing

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclpres, INSERT_VALUES, ib%pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclphi, lclphi, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclphi, INSERT_VALUES, ib%phi, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclold_pres, lclold_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclold_pres, INSERT_VALUES, ib%old_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      end associate

      ierr = 0
      return

   end subroutine update_orig_final_pres

#undef __FUNCT__
#define __FUNCT__"find_final_pressure"
   subroutine find_final_pressure(ib, ltx, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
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

      PetscScalar, dimension(:,:,:), pointer :: lclgradx_pres, lclgrady_pres, lclgradz_pres, pres
      PetscScalar, dimension(:,:,:), pointer :: ar2, rhs
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz

      associate(PetscLapcc => ib%PetscLapcc, cell => ltx%cell, solverLapcc => ib%solverLapcc, &
                alpha => ib%alpha)

      ! unpacking
      call DMGlobalToLocalBegin(ltx%oface(1), ib%gradx_pres, INSERT_VALUES, ib%lclgradx_pres, ierr)
      call DMGlobalToLocalEnd(ltx%oface(1), ib%gradx_pres, INSERT_VALUES, ib%lclgradx_pres, ierr)
      call DMGlobalToLocalBegin(ltx%oface(2), ib%grady_pres, INSERT_VALUES, ib%lclgrady_pres, ierr)
      call DMGlobalToLocalEnd(ltx%oface(2), ib%grady_pres, INSERT_VALUES, ib%lclgrady_pres, ierr)
      call DMGlobalToLocalBegin(ltx%oface(3), ib%gradz_pres, INSERT_VALUES, ib%lclgradz_pres, ierr)
      call DMGlobalToLocalEnd(ltx%oface(3), ib%gradz_pres, INSERT_VALUES, ib%lclgradz_pres, ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%gradx_pres, lclgradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%grady_pres, lclgrady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%gradz_pres, lclgradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90( ltx%cell4, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell4, ib%vec, vec, ierr) ; IB_CHECK_PETSC(ierr)

      call MatDestroy(ib%PetscLapcc, ierr)
      call KSPDestroy(ib%solverLapcc, ierr)

      ! creating matrix
      call DMCreateMatrix(cell, PetscLapcc, ierr);IB_CHECK_PETSC(ierr)

!      ! creating vectors
!      call DMCreateGlobalVector(cell, ib%rhs, ierr) ; IB_CHECK_PETSC(ierr)
!      call DMCreateGlobalVector(cell, ib%num, ierr) ; IB_CHECK_PETSC(ierr)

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
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               dV = ib%dV(i,j,k)
               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! Divergence of Viscous of gradient of phi
               rhs(i,j,k) =  divx(0,i,j,k) * lclgradx_pres(i  ,j,k) / (0.5 * sum(ib%dV(i-1:i,j,k))) &
                          +  divx(1,i,j,k) * lclgradx_pres(i+1,j,k) / (0.5 * sum(ib%dV(i:i+1,j,k))) &
                          +  divy(0,i,j,k) * lclgrady_pres(i,j  ,k) / (0.5 * sum(ib%dV(i,j-1:j,k))) &
                          +  divy(1,i,j,k) * lclgrady_pres(i,j+1,k) / (0.5 * sum(ib%dV(i,j:j+1,k))) &
                          +  divz(0,i,j,k) * lclgradz_pres(i,j,k  ) / (0.5 * sum(ib%dV(i,j,k-1:k))) &
                          +  divz(1,i,j,k) * lclgradz_pres(i,j,k+1) / (0.5 * sum(ib%dV(i,j,k:k+1)))

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%rhs, rhs, ierr)

      ! solver

      call KSPSolve(solverLapcc, ib%rhs, ib%num, ierr)

      call DMDAVecGetArrayF90(cell, ib%num, ar2, ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! delta_p
               pres(i,j,k) = ar2(i,j,k)

               ! solution
!              sol(3,i,j,k) = exp(-(time+dt/2.0_WP)) * scalar(0, ib, x)

               sol(3,i,j,k) = -(cos(x(1))*sin(x(2)) + sin(x(1))*cos(x(3)) + sin(x(3))*cos(x(2))) &
                              * exp(-2.0_WP*(time+dt/2.0_WP)*alpha)

               vec(3,i,j,k) = pres(i,j,k)

            end do
         end do
      end do

      ! packing
      call DMDAVecRestoreArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclgradx_pres, lclgradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclgradx_pres, INSERT_VALUES, ib%gradx_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclgrady_pres, lclgrady_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclgrady_pres, INSERT_VALUES, ib%grady_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclgradz_pres, lclgradz_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclgradz_pres, INSERT_VALUES, ib%gradz_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90(ltx%cell4, ib%vec, vec, ierr)

      ! Destroy after every iteration
!      call MatDestroy(ib%PetscLapcc, ierr)
      call VecDestroy(ib%num, ierr)
      call VecDestroy(ib%rhs, ierr)
!      call KSPDestroy(ib%solverLapcc, ierr)

      end associate

      ierr = 0
      return

   end subroutine find_final_pressure

#undef __FUNCT__
#define __FUNCT__"grad_pressure_init"
   subroutine grad_pressure_init(ib, ltx, ierr)
      use math_types
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

      PetscScalar :: dV
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:), pointer :: pres, lclpres
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz
      PetscScalar, dimension(:,:,:), pointer :: gradx_pres, grady_pres, gradz_pres
      PetscScalar, dimension(:,:,:), pointer :: lclgradx_pres, lclgrady_pres, lclgradz_pres

      associate (alpha => ib%alpha)

      ! unpack coordinates

      call DMDAVecGetArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%oface(1), ib%lclgradx_pres, lclgradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), ib%lclgrady_pres, lclgrady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), ib%lclgradz_pres, lclgradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMGlobalToLocalBegin(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMGlobalToLocalEnd(ltx%cell, ib%pres, INSERT_VALUES, ib%lclpres, ierr)
      call DMDAVecGetArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)

      ! initializing gradient of pressures

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%x(i), ib%ym(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i-1:i,j,k))

               ! Gx p^{n-1/2}
               gradx_pres(i,j,k) = dV * (gradx(0,i,j,k) * lclpres(i-1,j,k) &
                                      +  gradx(1,i,j,k) * lclpres(i  ,j,k))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(2), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%y(j), ib%zm(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j-1:j,k))

               !  Gy p^{n-1/2}
               grady_pres(i,j,k) = dV * (grady(0,i,j,k) * lclpres(i,j-1,k) &
                                      +  grady(1,i,j,k) * lclpres(i,j  ,k))

            end do
         end do
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(3), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =     (/ ib%xm(i), ib%ym(j), ib%z(k) /)
               dV = 0.5_WP * sum(ib%dV(i,j,k-1:k))

               !  Gz p^{n-1/2}
               gradz_pres(i,j,k) = dV * (gradz(0,i,j,k) * lclpres(i,j,k-1) &
                                      +  gradz(1,i,j,k) * lclpres(i,j,k  ))

            end do
         end do
      end do


      call DMDAVecRestoreArrayF90(ltx%cell, ltx%dV, ib%dV, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%pres, pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell, ib%lclpres, lclpres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%cell, ib%lclpres, INSERT_VALUES, ib%pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%gradx_pres, gradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%grady_pres, grady_pres, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%gradz_pres, gradz_pres, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(1), ib%lclgradx_pres, lclgradx_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), ib%lclgradx_pres, INSERT_VALUES, ib%gradx_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), ib%lclgrady_pres, lclgrady_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), ib%lclgrady_pres, INSERT_VALUES, ib%grady_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), ib%lclgradz_pres, lclgradz_pres, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), ib%lclgradz_pres, INSERT_VALUES, ib%gradz_pres, ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)


      end associate

      ierr = 0
      return

   end subroutine grad_pressure_init

#undef __FUNCT__
#define __FUNCT__"cn_step"
   subroutine cn_step(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw
      integer :: ierr

      associate (pressure_update_type => ib%pressure_update_type)

!     call bicgstab(ib, ltx, uvw, ierr)
!     call toy_cn(ib, ltx, uvw, ierr)

      if (ntime .eq. 0) then
         call find_steady_state_initial_pressure(ib, ltx, uvw, ierr)
         call grad_pressure_init(ib, ltx, ierr)
      end if

      call old_L(ib, ltx, uvw, ierr)
      call invert_L11(ib, ltx, uvw, ierr)
      call invert_L22(ib, ltx, uvw, ierr)
      call invert_L33(ib, ltx, uvw, ierr)
      call update_v(ib, ltx, uvw, ierr)
      call update_u(ib, ltx, uvw, ierr)
      call update_intermediate_vel(ib, ltx, uvw, ierr)
      call find_phi(ib, ltx, uvw, ierr)
      call update_final_vel(ib, ltx, uvw, ierr)

      select case (pressure_update_type)
      case (INCREMENTAL_UPDATE)
         call update_orig_final_pres(ib, ltx, uvw, ierr)
         call grad_pressure_init(ib, ltx, ierr)
      case (VISCOUS_CORRECTED_UPDATE)
         call update_final_pres(ib, ltx, uvw, ierr)
      case default
         IB_ABORT("unknown flag")
      end select

!     ! Check divergence-free condition
!     call check_divergence_free(ib, ltx, uvw, ierr)


      end associate
      ierr = 0

      return
   end subroutine cn_step

#undef __FUNCT__
#define __FUNCT__"forwardeuler_step"
   subroutine forwardeuler_step(ib, ltx, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer ::  sc, sol

      associate(cell => ltx%cell )

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%sc, sc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

               ! solution

               sol(i,j,k) = exp(-(time+dt))

               ! numerical

               sc(i,j,k) = sc(i,j,k) - dt * sc(i,j,k)

               IB_ASSERT(abs(sc(i,j,k)) .gt. 1.0E5_WP,  'scalar value blew')

            end do
         end do
      end do

      call DMDAVecRestoreArrayF90(cell, ib%sol, sol, ierr)
      call DMDAVecRESTOREArrayF90(cell, ib%sc, sc, ierr)

      end associate

      ierr = 0

      return
      end subroutine forwardeuler_step

#undef __FUNCT__
#define __FUNCT__"ab2_step"
   subroutine ab2_step(ib, ltx, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      real(WP), dimension(3) :: x

      PetscScalar, dimension(:,:,:), pointer ::  sc, sol, scminus1, scminus2

      associate(cell => ltx%cell, iter => ib%iter )

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      if (iter .eq. 0) then
         call DMCreateGlobalVector(cell, ib%scminus1, ierr) ; IB_CHECK_PETSC(ierr)
         call DMCreateGlobalVector(cell, ib%scminus2, ierr) ; IB_CHECK_PETSC(ierr)
      end if

      ! RHS vectors into F90 array
      call DMDAVecGetArrayF90(cell, ib%sc, sc, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%sol, sol, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%scminus1, scminus1, ierr) ; IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(cell, ib%scminus2, scminus2, ierr) ; IB_CHECK_PETSC(ierr)

      ! AB2
      if (iter .eq. 0) then
        call VecCopy(ib%sc, ib%scminus2, ierr)
        call DMDAVecRESTOREArrayF90(cell, ib%scminus2, scminus2, ierr)
        call backwardeuler_init(ib, ltx, ierr)
        call backwardeuler_step(ib, ltx, ierr)
        call VecCopy(ib%sc, ib%scminus1, ierr)
        call DMDAVecRESTOREArrayF90(cell, ib%scminus1, scminus1, ierr)
        iter = iter + 1
      else

         do k=t,t+p-1
            do j=s,s+n-1
               do i=r,r+m-1

                  x =  (/ ib%xm(i),  ib%ym(j),  ib%zm(k) /)

                  ! solution

                  sol(i,j,k) = exp(-(time+dt))

                  ! numerical

                  sc(i,j,k) =  scminus1(i,j,k) - 0.5_WP * dt * (3.0_WP * scminus1(i,j,k) - scminus2(i,j,k))


                  IB_ASSERT(abs(sc(i,j,k)) .gt. 1.0E5_WP,  'scalar value blew')

               end do
            end do
         end do

         call VecCopy(ib%scminus1, ib%scminus2,ierr)
         call VecCopy(ib%sc, ib%scminus1, ierr)
      end if

      call DMDAVecRestoreArrayF90(cell, ib%sol, sol, ierr)
      call DMDAVecRESTOREArrayF90(cell, ib%sc, sc, ierr)
      call DMDAVecRestoreArrayF90(cell, ib%scminus1, scminus1, ierr)
      call DMDAVecRESTOREArrayF90(cell, ib%scminus2, scminus2, ierr)

      end associate

      ierr = 0

      return
      end subroutine ab2_step

#undef __FUNCT__
#define __FUNCT__"check_divergence_free"
   subroutine check_divergence_free(ib, ltx, uvw, ierr)
      implicit none

      ! routine arguments
      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target :: uvw

      ! local variables
      character(len=str_medium) :: buffer
      PetscScalar :: L_inf, val, div
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      integer :: ierr


      PetscScalar, dimension(:,:,:), pointer :: lclu, lclv, lclw
      PetscScalar, dimension(:,:,:,:), pointer :: divx, divy, divz
      PetscScalar, dimension(:,:,:,:), pointer :: gradx, grady, gradz

      ! unpacking
      do i=1, 3
         call DMGlobalToLocalBegin(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
         call DMGlobalToLocalEnd(ltx%oface(i), uvw%gbl(i), INSERT_VALUES, uvw%lcl(i), ierr)
      end do

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecGetArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      val = 0.0_WP

      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               ! Divergence of velocity
               div =  (divx(0,i,j,k) * lclu(i,j,k) + divx(1,i,j,k) * lclu(i+1,j,k) &
                   +   divy(0,i,j,k) * lclv(i,j,k) + divy(1,i,j,k) * lclv(i,j+1,k) &
                   +   divz(0,i,j,k) * lclw(i,j,k) + divz(1,i,j,k) * lclw(i,j,k+1))

               div  = max(div, val)

            end do
         end do
      end do

      call parallel_max(div, L_inf)

      write(buffer, "(A25, es13.7)") "[ Divergence of Vel ] = ", L_inf
      IB_GLOBAL_ESSENTIAL(buffer)

      ! packing
      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%lcl(1), lclu, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(1), uvw%lcl(1), INSERT_VALUES, uvw%gbl(1), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%lcl(2), lclv, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(2), uvw%lcl(2), INSERT_VALUES, uvw%gbl(2), ierr)

      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%lcl(3), lclw, ierr);IB_CHECK_PETSC(ierr)
      call MYLocalToGlobalBegin(ltx%oface(3), uvw%lcl(3), INSERT_VALUES, uvw%gbl(3), ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradx, gradx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%grady, grady, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%gradz, gradz, ierr);IB_CHECK_PETSC(ierr)

      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divx, divx, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divy, divy, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%cell2, ib%divz, divz, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine check_divergence_free


end module time_integrating

! vim: set ts=3 sw=3 sts=3:
