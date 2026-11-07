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


module bicgstabing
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
   implicit none

contains


#undef __FUNCT__
#define __FUNCT__"bicgstab"
   subroutine bicgstab(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr
      character(len=str_medium) :: buffer

      PetscInt :: i, iter, max_iter
      PetscScalar :: tol
      PetscScalar, dimension(2) :: rho1, rho2, alpha, beta, omega, omega2
      PetscBool :: flag

      tol = 1.0E-8
      iter = 0
      max_iter = 100

      if (ntime .eq. 0) then  !!! remove if dt is not constant
         call create_matrix_and_solver(ib, ltx, uvw, ierr)
      end if

      ! set first guess to solution
      do i=1,2
      call VecSet(ib%vecsol(i), 1.0_WP, ierr)
      call VecCopy(ib%vecsol(i), ib%cgnum(i), ierr)
      end do
      call calculate_residual(ib, ltx, uvw, iter, ierr)
      do i=1,2
      call VecCopy(ib%vecr(i), ib%vecrtilde(i), ierr)
      end do

      ! check first guess's residual
      if (ib%residual .le. tol) then
         tol = ib%residual
         max_iter = 0
         return
      end if

      ! BiCGSTAB iteration
      do iter=1, max_iter

         ! STEP 3
         do i=1,2
         call VecDot(ib%vecrtilde(i), ib%vecr(i), rho1(i), ierr)
         end do
         rho1(1) = sum(rho1(1:2))
         if (fzero(rho1(1)) .eqv. .TRUE.) then
            call calculate_residual(ib, ltx, uvw, iter, ierr)
            tol = ib%residual

            write(buffer, "(A1, I3, A12, F20.12, A8)") "[", iter, "] residual = ", ib%residual, "Step 3"
            IB_GLOBAL_ESSENTIAL(buffer)

            return
         end if

         ! STEP 4
         if (iter .eq. 1) then
            do i=1,2
            call VecCopy(ib%vecr(i), ib%vecp(i), ierr)
            end do
         else
            beta(1) = (rho1(1)/rho2(1)) * (alpha(1)/omega(1))
            do i=1,2
            call VecAXPY(ib%vecp(i), -omega(1),  ib%vecv(i), ierr)
            call VecAYPX(ib%vecp(i), beta(1), ib%vecr(i), ierr)
            end do
         end if

         ! STEP 5
         ! phat = M.solve(p)
         do i=1,2
         call VecCopy(ib%vecp(i), ib%cgrhs(i), ierr)
         end do
         call invert_Q11(ib, ltx, uvw, ierr)
         call invert_Q22(ib, ltx, uvw, ierr)
         do i=1,2
         call VecCopy(ib%cgnum(i), ib%vecphat(i), ierr)
         end do

         ! v = A * phat
         call MatMult(ib%Q11, ib%vecphat(1), ib%vecv(1), ierr)
         call MatMultAdd(ib%Q12, ib%vecphat(2), ib%vecv(1), ib%vecv(1), ierr)
         call MatMult(ib%Q21, ib%vecphat(1), ib%vecv(2), ierr)
         call MatMultAdd(ib%Q22, ib%vecphat(2), ib%vecv(2), ib%vecv(2), ierr)

         ! alpha = rho1/ dot(rtilde, v)
         do i=1,2
         call VecDot(ib%vecrtilde(i), ib%vecv(i), alpha(i), ierr)
         end do
         alpha(1) = rho1(1)/sum(alpha(1:2))
         do i=1,2
         call VecWAXPY(ib%vecs(i), -alpha(1), ib%vecv(i), ib%vecr(i), ierr)
         end do

         ! STEP 6
         ! find norm(s)
         call VecCreateNest(PETSC_COMM_WORLD, 2 , PETSC_NULL_OBJECT, ib%vecs, ib%bigvec, ierr)
         call VecNorm(ib%bigvec,NORM_2, ib%norms, ierr)
         call VecDestroy(ib%bigvec, ierr)

         ib%residual = ib%norms/ib%normb

         if (ib%residual .le. tol) then
            ! x = x + alpha * phat
            do i=1,2
            call VecAXPY(ib%vecsol(i), alpha(1), ib%vecphat(i), ierr)
            end do
            tol = ib%residual

            write(buffer, "(A1, I3, A12, F20.12, A8)") "[", iter, "] residual = ", ib%residual, "Step 6"
            IB_GLOBAL_ESSENTIAL(buffer)

            return
         end if

         ! STEP 7
         ! shat = M.solve(s)
         do i=1,2
         call VecCopy(ib%vecs(i), ib%cgrhs(i), ierr)
         end do
         call invert_Q11(ib, ltx, uvw, ierr)
         call invert_Q22(ib, ltx, uvw, ierr)
         do i=1,2
         call VecCopy(ib%cgnum(i), ib%vecshat(i), ierr)
         end do
         ! t = A * shat
         call MatMult(ib%Q11, ib%vecshat(1), ib%vect(1), ierr)
         call MatMultAdd(ib%Q12, ib%vecshat(2), ib%vect(1), ib%vect(1), ierr)
         call MatMult(ib%Q21, ib%vecshat(1), ib%vect(2), ierr)
         call MatMultAdd(ib%Q22, ib%vecshat(2), ib%vect(2), ib%vect(2), ierr)

         ! omega = dot(t, s)/ dot(t, t)
         do i=1,2
         call VecDot(ib%vect(i), ib%vecs(i), omega(i), ierr)
         end do
         omega(1) = sum(omega(1:2))
         do i=1,2
         call VecDot(ib%vect(i), ib%vect(i), omega2(i), ierr)
         end do
         omega(2) = sum(omega2(1:2))
         omega(1) = omega(1)/omega(2)

         ! x = x + alpha*phat + omega * shat
         do i=1,2
         call VecAXPBY(ib%vecshat(i), alpha(1), omega(1), ib%vecphat(i), ierr)
         end do
         do i=1,2
         call VecAXPY(ib%vecsol(i), 1.0_WP, ib%vecshat(i), ierr)
         end do

         ! r = s - omega * t
         do i=1,2
         call VecWAXPY(ib%vecr(i), -omega(1), ib%vect(i), ib%vecs(i), ierr)
         end do

         ! STEP 8
         rho2(1) = rho1(1)
         call calculate_residual(ib, ltx, uvw, iter, ierr)

         if (ib%residual .le. tol) then
            tol = ib%residual
            max_iter = i

            write(buffer, "(A1, I3, A12, F20.12, A8)") "[", iter, "] residual = ", ib%residual, "Step 8"
            IB_GLOBAL_ESSENTIAL(buffer)

            return
         end if

         if (fzero(omega(1)) .eqv. .TRUE.) then
            tol = ib%residual

            write(buffer, "(A1, I3, A12, F20.12, A8)") "[", iter, "] residual = ", ib%residual, "Step 9"
            IB_GLOBAL_ESSENTIAL(buffer)

            return
         end if

! crazy check
!         ! find norm of b - Ax (this happens before iteration)
!         do i=1,2
!         call VecScale(ib%vecsol(i), -1.0_WP, ierr)
!         end do
!         call MatMultAdd(ib%Q11, ib%vecsol(1), ib%cgb(1), ib%cgnum(1), ierr)
!         call MatMultAdd(ib%Q12, ib%vecsol(2), ib%cgnum(1), ib%cgnum(1), ierr)
!         call MatMultAdd(ib%Q21, ib%vecsol(1), ib%cgb(2), ib%cgnum(2), ierr)
!         call MatMultAdd(ib%Q22, ib%vecsol(2), ib%cgnum(2), ib%cgnum(2), ierr)
!
!         call VecCreateNest(PETSC_COMM_WORLD, 2 , PETSC_NULL_OBJECT, ib%cgnum, ib%bigvec, ierr)
!         call VecNorm(ib%bigvec,NORM_2, ib%normr, ierr)
!         call VecDestroy(ib%bigvec, ierr)
!
!         ! scale back
!         do i=1,2
!         call VecScale(ib%vecsol(i), -1.0_WP, ierr)
!         end do
!
!         ib%residual = ib%normr/ib%normb
!

         write(buffer, "(A1, I3, A12, F20.12)") "[", iter, "] residual = ", ib%residual
         IB_GLOBAL_ESSENTIAL(buffer)

      end do

      ierr = 0
      return
   end subroutine bicgstab


#undef __FUNCT__
#define __FUNCT__"check_mat_symmetry"
   subroutine check_mat_symmetry(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr
      PetscBool :: flag


      call MatEqual(ib%Q21, ib%Q12, flag, ierr)
      if (flag .eqv. .TRUE.) then
         print*, "MATRIX IS SAME"
      else
         print*, "MATRIX IS NOT THE SAME"
      end if

      ierr = 0
      return
   end subroutine check_mat_symmetry

#undef __FUNCT__
#define __FUNCT__"calculate_residual"
   subroutine calculate_residual(ib, ltx, uvw, iter, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      PetscInt :: i, iter

      ! find norm of b
      call VecCreateNest(PETSC_COMM_WORLD, 2 , PETSC_NULL_OBJECT, ib%cgb, ib%bigvec, ierr)
      call VecNorm(ib%bigvec,NORM_2, ib%normb, ierr)
      call VecDestroy(ib%bigvec, ierr)

      if (fzero(ib%normb) .eqv. .TRUE.) &
         ib%normb = 1.0_WP

      if (iter .eq. 0) then
         ! find norm of b - Ax (this happens before iteration)
         do i=1,2
         call VecScale(ib%vecsol(i), -1.0_WP, ierr)
         end do
         call MatMultAdd(ib%Q11, ib%vecsol(1), ib%cgb(1), ib%vecr(1), ierr)
         call MatMultAdd(ib%Q12, ib%vecsol(2), ib%vecr(1), ib%vecr(1), ierr)
         call MatMultAdd(ib%Q21, ib%vecsol(1), ib%cgb(2), ib%vecr(2), ierr)
         call MatMultAdd(ib%Q22, ib%vecsol(2), ib%vecr(2), ib%vecr(2), ierr)

         call VecCreateNest(PETSC_COMM_WORLD, 2 , PETSC_NULL_OBJECT, ib%vecr, ib%bigvec, ierr)
         call VecNorm(ib%bigvec,NORM_2, ib%normr, ierr)
         call VecDestroy(ib%bigvec, ierr)

         ! scale back
         do i=1,2
         call VecScale(ib%vecsol(i), -1.0_WP, ierr)
         end do


      else

         call VecCreateNest(PETSC_COMM_WORLD, 2 , PETSC_NULL_OBJECT, ib%vecr, ib%bigvec, ierr)
         call VecNorm(ib%bigvec,NORM_2, ib%normr, ierr)
         call VecDestroy(ib%bigvec, ierr)

      end if

      ib%residual = ib%normr/ib%normb


!      if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )&
!         print*, normb
!      if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )&
!         print*, normr
!      if (ltx%info(1)%rank .eq. 1 .and. ltx%info(2)%rank .eq. 1 .and. ltx%info(3)%rank .eq. 1 )&
!         print*, normr/normb

      ierr = 0
      return
   end subroutine calculate_residual

#undef __FUNCT__
#define __FUNCT__"invert_Q22"
   subroutine invert_Q22(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      ! ib%solverQ11
      call KSPSolve(ib%solverQ22, ib%cgrhs(2), ib%cgnum(2), ierr)

      ierr = 0
      return
   end subroutine invert_Q22

#undef __FUNCT__
#define __FUNCT__"invert_Q11"
   subroutine invert_Q11(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      ! ib%solverQ11
      call KSPSolve(ib%solverQ11, ib%cgrhs(1), ib%cgnum(1), ierr)

      ierr = 0
      return
   end subroutine invert_Q11

#undef __FUNCT__
#define __FUNCT__"create_matrix_and_solver"
   subroutine create_matrix_and_solver(ib, ltx, uvw, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      type(var_t), target  :: uvw
      integer :: ierr

      MatStencil, dimension(4) :: row
      MatStencil, dimension(4,7) :: col
      PetscScalar, dimension(7) :: val

      PetscInt, parameter :: ONE = 1
      PetscInt, parameter :: SEVEN = 7

      PetscScalar :: normr, normb
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(3) :: x
      PetscScalar, dimension(:,:,:), pointer :: u, v, w, pres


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

      call DMDAVecGetArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

!-----------------------------------------------------------------------------------------------
      if (ntime .eq. 0) then
      ! creating matrix
      call DMCreateMatrix(ltx%cell, ib%Q11, ierr);IB_CHECK_PETSC(ierr)

      ! create global sub-vectors
      do i=1,2
         call DMCreateGlobalVector(ltx%cell, ib%cgrhs(i), ierr) ; IB_CHECK_PETSC(ierr)
         call DMCreateGlobalVector(ltx%cell, ib%cgnum(i), ierr) ; IB_CHECK_PETSC(ierr)
         call DMCreateGlobalVector(ltx%cell, ib%cgb(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecr(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecrtilde(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecp(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecphat(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecs(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecshat(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecv(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vect(i), ierr) ; IB_CHECK_PETSC(ierr)
         call VecDuplicate(ib%cgrhs(i), ib%vecsol(i), ierr) ; IB_CHECK_PETSC(ierr)
      end do

      ! loop indexes per processor
      call DMDAGetCorners(ltx%cell, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! matrix A11
      do k=t,t+p-1
         do j=s,s+n-1
            do i=r,r+m-1

               row(MatStencil_i) = i
               row(MatStencil_j) = j
               row(MatStencil_k) = k

               l = 1
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k - 1

               l = 2
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j - 1
               col(MatStencil_k, l) = k

               l = 3
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i - 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 4
               val(l) = -2000.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 5
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i + 1
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k

               l = 6
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j + 1
               col(MatStencil_k, l) = k

               l = 7
               val(l) = 1.0_WP
               col(MatStencil_i, l) = i
               col(MatStencil_j, l) = j
               col(MatStencil_k, l) = k + 1

               call MatSetValuesStencil(ib%Q11, ONE, row, SEVEN, col, val, INSERT_VALUES, ierr)

            end do
         end do
      end do

      call MatAssemblyBegin(ib%Q11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)
      call MatAssemblyEnd  (ib%Q11, MAT_FINAL_ASSEMBLY, ierr) ; IB_CHECK_PETSC(ierr)

!-----------------------------------------------------------------------------------------------
      ! CREATE TEST MATRIX Q12 (-transpose(Q11))
      call MatDuplicate(ib%Q11, MAT_COPY_VALUES, ib%Q12, ierr)
      call MatTranspose(ib%Q12, MAT_REUSE_MATRIX, ib%Q12, ierr)
      call MatScale(ib%Q12, -1.0_WP, ierr)

      ! CREATE TEST MATRIX Q21 (-transpose(Q12))
      call MatDuplicate(ib%Q12, MAT_COPY_VALUES, ib%Q21, ierr)
      call MatTranspose(ib%Q21, MAT_REUSE_MATRIX, ib%Q21, ierr)
      call MatScale(ib%Q21, -1.0_WP, ierr)

      ! CREATE TEST MATRIX Q22 (transpose(Q21))
      call MatDuplicate(ib%Q21, MAT_COPY_VALUES, ib%Q22, ierr)
      call MatTranspose(ib%Q22, MAT_REUSE_MATRIX, ib%Q22, ierr)
!-----------------------------------------------------------------------------------------------

      ! set up ib%solverQ11
      call KSPCreate(PETSC_COMM_WORLD, ib%solverQ11, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetType(ib%solverQ11, "ibcgs", ierr)
      call KSPSetFromOptions(ib%solverQ11, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(ib%solverQ11, ib%Q11, ib%Q11, ierr) ; IB_CHECK_PETSC(ierr)


      ! set up ib%solverQ22
      call KSPCreate(PETSC_COMM_WORLD, ib%solverQ22, ierr) ; IB_CHECK_PETSC(ierr)

      call KSPSetType(ib%solverQ22, "ibcgs", ierr)
      call KSPSetFromOptions(ib%solverQ22, ierr); IB_CHECK_PETSC(ierr)

      call KSPSetOperators(ib%solverQ22, ib%Q22, ib%Q22, ierr) ; IB_CHECK_PETSC(ierr)

      ! Initialize rhs vector (or b) to 1.0_WP
      do i=1,2
      call VecSet(ib%cgrhs(i), 1.0_WP, ierr)
      call VecSet(ib%cgb(i), 1.0_WP, ierr)
      end do

      end if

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

      call DMDAVecRestoreArrayF90(ltx%oface(1), uvw%gbl(1), u, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(2), uvw%gbl(2), v, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(ltx%oface(3), uvw%gbl(3), w, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0

      return

   end subroutine create_matrix_and_solver

end module bicgstabing

! vim: set ts=3 sw=3 sts=3:
