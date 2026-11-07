#include "config.h"

#include <petscversion.h>

#if PETSC_VERSION_LT(3, 6, 0)
#  include <finclude/petscmatdef.h>
#  include <finclude/petsckspdef.h>
#else
#  include <petsc/finclude/petscmatdef.h>
#  include <petsc/finclude/petsckspdef.h>
#endif

module ibpm_types
   use precision
   use struct_types
   use flow_types
   use petscdmda
   implicit none

   type :: ibpm_t

      PetscInt :: pressure_update_type
      PetscScalar :: alpha

      KSP :: solver
      Mat :: PetscLap
      Mat :: PetscAdv
      Mat :: PetscIplus
      Mat :: PetscIminus
      Mat :: PetscDiv
      Mat :: PetscGrad
      Mat :: PetscLapcc
      Mat :: PetscL11, PetscL22, PetscL33
      KSP :: solverL11, solverL22, solverL33, solverLapcc

      DM :: packer

      Vec, dimension(1) :: nullvec
      Vec :: pres, phi, old_pres
      Vec :: lclpres, lclphi, lclold_pres
      Vec :: gradx_pres, grady_pres, gradz_pres
      Vec :: lclgradx_pres, lclgrady_pres, lclgradz_pres
      Vec :: vec
      Vec :: old_u, old_v, old_w
      Vec :: lclold_u, lclold_v, lclold_w
      Vec, dimension(3) :: area, lclarea
      Vec :: divx  , divy  , divz
      Vec :: divx_u, divx_v, divx_w
      Vec :: divy_u, divy_v, divy_w
      Vec :: divz_u, divz_v, divz_w
      Vec :: IplusL, lclIplusL
      Vec :: gradx  , grady  , gradz

      ! uu block
      Vec :: gradx_x, grady_y, gradz_z

      ! uv block
      Vec :: gradx_y, grady_x

      ! uw block
      Vec :: gradx_z, gradz_x

      ! uw block
      Vec :: grady_z, gradz_y

      ! transport vectors
      Vec :: sc, sol, num, bc, rhs, oldscalar, scminus1, scminus2

      ! standard stuff
      PetscScalar :: old_timestep, iter
      PetscScalar :: xL, yL, zL
      PetscScalar, dimension(:,:,:), pointer :: dV
      PetscScalar, dimension(:), pointer :: dx, dy, dz
      PetscScalar, dimension(:), pointer :: xm, ym, zm
      PetscScalar, dimension(:), pointer :: x, y, z

      ! BiCGSTAB
      PetscScalar :: residual, normr, normb, norms
      Mat :: Q11, Q12, Q21, Q22
      Vec, dimension(2) :: subvec, cgrhs, cgnum, cgb
      Vec, dimension(2) :: vecr, vecrtilde, vecp, vecphat, vecs, vecshat, vecv, vect, vecsol
      Vec :: bigvec
      KSP :: solverQ11, solverQ22

      ! index mapping for MatCreate routines
      Vec :: cc_map, oface_map, edge_map, map

      ! matrices with matcreate
      Mat, dimension(3) :: G, one_gradient
      Mat, dimension(9) :: sub_one_gradient
      Mat :: cc_G, full_one_gradient, full_two_divergence
      Mat, dimension(9) :: sub_two_divergence
      Mat, dimension(3) :: two_divergence
      Mat :: LG
      Mat, dimension(3) :: tempMat


      Vec :: composite_gradient_pressure, ggp, dggp
      Vec, dimension(3) :: grad_pres

   end type ibpm_t

contains

#undef __FUNCT__
#define __FUNCT__"MYLocalToGLobalBegin"
   subroutine MYLocalToGlobalBegin(myDM, L, mode, G,  ierr)
      implicit none

      DM :: myDM
      Vec :: L, G
      InsertMode :: mode

      ! routine arguments
      PetscInt :: r, s, t
      PetscInt :: m, n, p
      PetscScalar, dimension(:,:,:), pointer :: L3D, G3D
      integer :: ierr

      call DMDAGetCorners(myDM, r, s, t, m, n, p, ierr);IB_CHECK_PETSC(ierr)


      call DMDAVecGetArrayF90(myDM, G, G3D, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecGetArrayF90(myDM, L, L3D, ierr);IB_CHECK_PETSC(ierr)

      G3D = L3D(r:r+m-1, s:s+n-1, t:t+p-1)

      call DMDAVecRestoreArrayF90(myDM, G, G3D, ierr);IB_CHECK_PETSC(ierr)
      call DMDAVecRestoreArrayF90(myDM, L, L3D, ierr);IB_CHECK_PETSC(ierr)

      ierr = 0
      return

   end subroutine MyLocalToGlobalBegin
end module ibpm_types

! vim: set ts=3 sw=3 sts=3:

