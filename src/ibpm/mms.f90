#include "config.h"

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscsysdef.h>
#  include <finclude/petscvecdef.h>
#  include <finclude/petscdmdef.h>
#  include <finclude/petscdmdadef.h>
#else
#  include <petsc/finclude/petscsysdef.h>
#  include <petsc/finclude/petscvecdef.h>
#  include <petsc/finclude/petscdmdef.h>
#  include <petsc/finclude/petscdmdadef.h>
#endif


module mmsing
   use fileio
   use ibpm_types
   use parallel
   use ibpming
   use exactsolution
   implicit none

contains

#undef __FUNCT__
#define __FUNCT__"error_cal"
   subroutine error_cal(ib, ltx, ierr)
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr

!     call temporal_printing(ib, ltx, ierr)

     call error_of_vector(0, ib, ltx, ierr)
     call error_of_vector(1, ib, ltx, ierr)
     call error_of_vector(2, ib, ltx, ierr)
!     call error_of_vector(3, ib, ltx, ierr)

      ierr = 0
      return
   end subroutine error_cal

#undef __FUNCT__
#define __FUNCT__"error_of_vector"
   subroutine error_of_vector(component, ib, ltx, ierr)
      use parsing
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr
      integer :: iunit

      real(WP) :: val
      real(WP), dimension(0:3) :: err
      real(WP), dimension(0:2) :: avg1, avg2
      real(WP), dimension(9) :: buf1, buf2

      PetscInt :: component
      PetscInt :: i, j, k
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      PetscInt :: cell_count
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      associate ( dx => ib%dx, dy => ib%dy, dz => ib%dz, dV => ib%dV, &
                  xL => ib%xL, yL => ib%yL, zL => ib%zL, cell => ltx%cell, &
                  cell4 => ltx%cell4 )

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! get exact solution and numerical solution
      call DMDAVecGetArrayF90(cell4, ib%sol, sol, ierr)
      call DMDAVecGetArrayF90(cell4, ib%vec, vec, ierr)

      avg1 = 0.0_WP
      buf1 = 0.0_WP
      buf2 = 0.0_WP

      do k =t,t+p-1
         do j =s,s+n-1
            do i =r,r+m-1

               avg1(0) = avg1(0) + dV(i,j,k)
               avg1(1) = avg1(1) + dV(i,j,k) * sol(component,i,j,k)   ! analytical
               avg1(2) = avg1(2) + dV(i,j,k) * vec(component,i,j,k)  ! numerical

            end do
         end do
      end do

      call parallel_sum(avg1, avg2)

      avg1 = 0.0_WP

      do k =t,t+p-1
         do j =s,s+n-1
            do i =r,r+m-1

               avg1(0) = avg1(0) + dV(i,j,k)
               avg1(1) = avg1(1) + dV(i,j,k) * real(sol(component,i,j,k), WP)  ! analytical
               avg1(2) = avg1(2) + dV(i,j,k) * real(vec(component,i,j,k), WP) ! numerical

            end do
         end do
      end do

      call parallel_sum(avg1, avg2)

      err = 0.0_WP

      do k =t,t+p-1
         do j =s,s+n-1
            do i =r,r+m-1

               val = abs(sol(component,i,j,k)-vec(component,i,j,k))

               err(0) =     err(0) + dV(i,j,k)
               err(1) =     err(1) + dV(i,j,k) * val
               err(2) =     err(2) + dV(i,j,k) * val ** 2
               err(3) = max(err(3), val)

            end do
         end do
      end do

      ! sum over processes

      k = 0
         do i=0,2 ! Type of error (L0, L1 and L2)
            k = k + 1
            buf1(k) = err(i)
         end do

      call parallel_sum(buf1, buf2)

      k = 0
         do i=0,2
            k = k + 1
            err(i) = buf2(k)
         end do

      k = 0
         do i=3,3 ! Type of error (L infinity)
            k = k + 1
            buf1(k) = err(i)
         end do

      call parallel_max(buf1(1:3), buf2(1:3))

      k = 0
         do i=3,3
            k = k + 1
            err(i) = buf2(k)
         end do

      ! normalize

      err(1) =      err(1) / err(0)
      err(2) = sqrt(err(2) / err(0))

      ! report

      call parser_get(global_parser,"x", "Cell count", cell_count)

      if (IB_RANK.eq.IB_ROOT) then
         iunit = iopen()
         open(iunit, file='results.txt', form='formatted', iostat=ierr, access='APPEND')

!         write(*, '(a16)') 'ERRORS ON SCALAR'
!         write(*, '(a17,3a14)') '                 ', &
!                                '      L1      ',    &
!                                '      L2      ',    &
!                                '     Linf     '
         write(iunit, '(a17,i4,i4,3es17.8)') 'Full cells       ', cell_count, component+1, err(1), err(2), err(3)

         close(iclose(iunit))
      end if

      ierr = 0

      IB_GLOBAL_LVERBOSE('vector_mms done.')

      call DMDAVecRestoreArrayF90( cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90( cell4, ib%vec, vec, ierr)

      end associate

      return
   end subroutine error_of_vector

#undef __FUNCT__
#define __FUNCT__"temporal_printing"
   subroutine temporal_printing(ib, ltx, ierr)
      use parsing
      implicit none

      type(ibpm_t) :: ib
      type(lattices_t) :: ltx
      integer :: ierr
      integer :: iunit, rank, world_size

      real(WP) :: val
      real(WP), dimension(0:3) :: err

      PetscInt :: component
      PetscInt :: i, j, k, l
      PetscInt :: r, s, t
      PetscInt :: m, n, p

      PetscInt :: cell_count
      PetscScalar, dimension(:,:,:,:), pointer :: vec, sol

      associate ( dx => ib%dx, dy => ib%dy, dz => ib%dz, dV => ib%dV, &
                  xL => ib%xL, yL => ib%yL, zL => ib%zL, cell => ltx%cell, &
                  cell4 => ltx%cell4 )

      ! loop indexes per processor
      call DMDAGetCorners(ltx%oface(1), r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)

      ! get exact solution and numerical solution
      call DMDAVecGetArrayF90(cell4, ib%sol, sol, ierr)
      call DMDAVecGetArrayF90(cell4, ib%vec, vec, ierr)

      ! report
      call parser_get(global_parser,"x", "Cell count", cell_count)

      call MPI_Comm_size(PETSC_COMM_WORLD, world_size, ierr)

      do l=0, world_size-1
         call MPI_Comm_rank(PETSC_COMM_WORLD, rank, ierr)
         if (rank .eq. l) then
            do k=t,t+p-1
               do j=s,s+n-1
                  do i=r,r+m-1

                     iunit = iopen()
                     open(iunit, file='temporal.txt', form='formatted', iostat=ierr, access='APPEND')

                     write(iunit, '(3i4, 4es14.5)') i, j, k, vec(0,i,j,k),  vec(1,i,j,k), vec(2,i,j,k), vec(3,i,j,k)

                     close(iclose(iunit))

                  end do
               end do
            end do
         end if
      call MPI_Barrier(PETSC_COMM_WORLD, ierr)
      end do

      ierr = 0

      IB_GLOBAL_LVERBOSE('temporal printing done.')

      call DMDAVecRestoreArrayF90( cell4, ib%sol, sol, ierr)
      call DMDAVecRestoreArrayF90( cell4, ib%vec, vec, ierr)

      end associate

      return
   end subroutine temporal_printing

end module mmsing

! vim: set ts=3 sw=3 sts=3:
