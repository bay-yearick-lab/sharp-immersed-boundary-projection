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


module exactsolution
   use ibpm_types
   implicit none

   integer, parameter :: SC_VAL = 0
   integer, parameter :: SC_GRAD_X = 1
   integer, parameter :: SC_GRAD_Y = 2
   integer, parameter :: SC_GRAD_Z = 3
   integer, parameter :: SC_LAP = 4
   integer, parameter :: VEC_LAP_U = 5
   integer, parameter :: CONV_GRAD = 6
   integer, parameter :: VIS_GRAD = 7

contains

   function scalar(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component
      real(WP) :: y

      y = fcn(component, ib, x, SC_VAL)

      return
   end function scalar

   function gradient_x(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, SC_GRAD_X)

      return
   end function gradient_x

   function gradient_y(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, SC_GRAD_Y)

      return
   end function gradient_y

   function gradient_z(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, SC_GRAD_Z)

      return
   end function gradient_z

   function laplacian(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, SC_LAP)

      return
   end function laplacian

   function div_lap_u(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, VEC_LAP_U)

      return
   end function div_lap_u

   function ccdiv_u(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(0, ib, x, SC_GRAD_X) &
        + fcn(1, ib, x, SC_GRAD_Y) &
        + fcn(2, ib, x, SC_GRAD_Z)

      return
   end function ccdiv_u

   function duudx(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, CONV_GRAD)

      return
   end function duudx

   function viscous_grad(component, ib, x) result(y)
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer :: component

      real(WP) :: y

      y = fcn(component, ib, x, VIS_GRAD)

      return
   end function viscous_grad


#undef __FUNCT__
#define __FUNCT__ "fcn"
   function fcn(component, ib, x, flag) result(y)
      use math_types
      implicit none

      type(ibpm_t) :: ib
      real(WP), dimension(3), intent(in) :: x
      integer, intent(in) :: flag
      integer :: component

      real(WP) :: y

      associate (xL => ib%xL, yL => ib%yL, zL => ib%zL)

      select case (flag)
      case (SC_VAL)
      if (component .eq. 0) then
         y = sin(twoPi * x(1) / xL) &
           * cos(twoPi * x(2) / yL) &
           * sin(twoPi * x(3) / zL)
      else if (component .eq. 1) then
         y = sin(2.0_WP * twoPi * x(1) / xL) &
           * sin(         twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = cos(2.0_WP * twoPi * x(1) / xL) &
           * cos(2.0_WP * twoPi * x(2) / yL) &
           * cos(         twoPi * x(3) / zL)
      endif
      case (SC_GRAD_X)
      if (component .eq. 0) then
         y = + twoPi / xL &
           * cos(twoPi * x(1) / xL) &
           * cos(twoPi * x(2) / yL) &
           * sin(twoPi * x(3) / zL)
      else if (component .eq. 1) then
         y = + 2.0_WP * twoPi / xL  &
           * cos(2.0_WP * twoPi * x(1) / xL) &
           * sin(         twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = - 2.0_WP * twoPi / xL &
           * sin(2.0_WP * twoPi * x(1) / xL) &
           * cos(2.0_WP * twoPi * x(2) / yL) &
           * cos(         twoPi * x(3) / zL)
      endif
      case (SC_GRAD_Y)
      if (component .eq. 0) then
         y = - twoPi / yL &
           * sin(twoPi * x(1) / xL) &
           * sin(twoPi * x(2) / yL) &
           * sin(twoPi * x(3) / zL)
      else if (component .eq. 1) then
         y = + twoPi / yL &
           * sin(2.0_WP * twoPi * x(1) / xL) &
           * cos(         twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = - 2.0_WP * twoPi / yL &
           * cos(2.0_WP * twoPi * x(1) / xL) &
           * sin(2.0_WP * twoPi * x(2) / yL) &
           * cos(         twoPi * x(3) / zL)
      endif
      case (SC_GRAD_Z)
      if (component .eq. 0) then
         y = + twoPi / zL &
           * sin(twoPi * x(1) / xL) &
           * cos(twoPi * x(2) / yL) &
           * cos(twoPi * x(3) / zL)
      else if (component .eq. 1) then
         y = + twoPi / zL &
           * sin(2.0_WP * twoPi * x(1) / xL) &
           * sin(         twoPi * x(2) / yL) &
           * cos(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = - twoPi / zL &
           * cos(2.0_WP * twoPi * x(1) / xL) &
           * cos(2.0_WP * twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)
      endif
      case (SC_LAP)
      if (component .eq. 0) then
         y = - twoPi ** 2 * ( 1.0_WP / xL ** 2       &
                            + 1.0_WP / yL ** 2       &
                            + 1.0_WP / zL ** 2 )     &
           * sin(twoPi * x(1) / xL)                  &
           * cos(twoPi * x(2) / yL)                  &
           * sin(twoPi * x(3) / zL)
      else if (component .eq. 1) then
         y = - twoPi ** 2 * ( 4.0_WP / xL ** 2       &
                            + 1.0_WP / yL ** 2       &
                            + 1.0_WP / zL ** 2 )     &
           * sin(2.0_WP * twoPi * x(1) / xL)         &
           * sin(         twoPi * x(2) / yL)         &
           * sin(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = - twoPi ** 2 * ( 4.0_WP / xL ** 2       &
                            + 4.0_WP / yL ** 2       &
                            + 1.0_WP / zL ** 2 )     &
           * cos(2.0_WP * twoPi * x(1) / xL)                  &
           * cos(2.0_WP * twoPi * x(2) / yL)                  &
           * cos(         twoPi * x(3) / zL)
      endif
      case (VEC_LAP_U)
      if (component .eq. 0) then

!         y =   - (twoPi / xL)**2       &
!           *  sin(twoPi * x(1) / xL)     &
!           *  cos(twoPi * x(2) / yL)     &
!           *  cos(twoPi * x(3) / zL)

!         y =   - 0.5_WP/xL * (twoPi / yL)**2 * (xL + yL) &
!           *  sin(twoPi * x(1) / xL)     &
!           *  cos(twoPi * x(2) / yL)     &
!           *  cos(twoPi * x(3) / zL)

!         y =   - 0.5_WP/xL * (twoPi / zL)**2 * (xL - 2.0_WP*zL) &
!           *  sin(twoPi * x(1) / xL)     &
!           *  cos(twoPi * x(2) / yL)     &
!           *  cos(twoPi * x(3) / zL)

         y = - twoPi ** 2 * ( 1.0_WP / xL ** 2     &
                            + 0.5_WP / yL ** 2     &
                            + 0.5_WP / zL ** 2 )   &
           * sin(twoPi * x(1) / xL)                &
           * cos(twoPi * x(2) / yL)                &
           * sin(twoPi * x(3) / zL)                &
              + twoPi ** 2 * ( 1.0_WP / (xL * zL)) &
           * sin(2.0_WP * twoPi * x(1) / xL) &
           * cos(2.0_WP * twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL) &
              + twoPi ** 2 * ( 1.0_WP / (xL * yL)) &
           * cos(2.0_WP * twoPi * x(1) / xL) &
           * cos(         twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)

      else if (component .eq. 1) then
         y = - twoPi ** 2 * ( 2.0_WP / xL ** 2     &
                            + 1.0_WP / yL ** 2     &
                            + 0.5_WP / zL ** 2 )   &
           * sin(2.0_WP * twoPi * x(1) / xL)       &
           * sin(         twoPi * x(2) / yL)       &
           * sin(         twoPi * x(3) / zL)       &
              - twoPi ** 2 * ( 0.5_WP / (xL * yL)) &
           * cos(twoPi * x(1) / xL) &
           * sin(twoPi * x(2) / yL) &
           * sin(twoPi * x(3) / zL) &
              + twoPi ** 2 * ( 1.0_WP / (yL * zL)) &
           * cos(2.0_WP * twoPi * x(1) / xL) &
           * sin(2.0_WP * twoPi * x(2) / yL) &
           * sin(         twoPi * x(3) / zL)
      else if (component .eq. 2) then
         y = - twoPi ** 2 * ( 2.0_WP / xL ** 2     &
                            + 2.0_WP / yL ** 2     &
                            + 1.0_WP / zL ** 2 )   &
           * cos(2.0_WP * twoPi * x(1) / xL)       &
           * cos(2.0_WP * twoPi * x(2) / yL)       &
           * cos(         twoPi * x(3) / zL)       &
              + twoPi ** 2 * ( 0.5_WP / (xL * zL)) &
           * cos(twoPi * x(1) / xL) &
           * cos(twoPi * x(2) / yL) &
           * cos(twoPi * x(3) / zL) &
              + twoPi ** 2 * ( 0.5_WP / (yL * zL)) &
           * sin(2.0_WP * twoPi * x(1) / xL) &
           * cos(         twoPi * x(2) / yL) &
           * cos(         twoPi * x(3) / zL)
      end if
      case (CONV_GRAD)
      if (component .eq. 0) then

         y =   4.0_WP * twoPi / xL       &
           *  cos(twoPi * x(1) / xL)     &
           *  sin(twoPi * x(1) / xL)     &
           * (cos(twoPi * x(2) / yL))**2 &
           * (cos(twoPi * x(3) / zL))**2

         y = y + twoPi / yL                    &
           * (sin(2.0_WP * twoPi * x(1) / xL)  &
           *  cos(2.0_WP * twoPi * x(2) / yL)  &
           * (cos(twoPi * x(3) / zL))**2)

         y = y - 2.0_WP * twoPi / zL           &
           * (sin(2.0_WP * twoPi * x(1) / xL)  &
           *  cos(2.0_WP * twoPi * x(3) / zL)  &
           * (cos(twoPi * x(2) / yL))**2)

      else if (component .eq. 1) then

         y =  + twoPi / xL                     &
           * (cos(2.0_WP * twoPi * x(1) / xL)  &
           *  sin(2.0_WP * twoPi * x(2) / yL)  &
           * (cos(twoPi * x(3) / zL))**2)

         y = y +  4.0_WP * twoPi / yL    &
           *  cos(twoPi * x(2) / yL)     &
           *  sin(twoPi * x(2) / yL)     &
           * (cos(twoPi * x(1) / xL))**2 &
           * (cos(twoPi * x(3) / zL))**2

         y = y - 2.0_WP * twoPi / zL           &
           * (sin(2.0_WP * twoPi * x(2) / yL)  &
           *  cos(2.0_WP * twoPi * x(3) / zL)  &
           * (cos(twoPi * x(1) / xL))**2)

      else if (component .eq. 2) then

         y =  - 2.0_WP * twoPi / xL            &
           * (cos(2.0_WP * twoPi * x(1) / xL)  &
           *  sin(2.0_WP * twoPi * x(3) / zL)  &
           * (cos(twoPi * x(2) / yL))**2)

         y = y - 2.0_WP * twoPi / yL           &
           * (cos(2.0_WP * twoPi * x(2) / yL)  &
           *  sin(2.0_WP * twoPi * x(3) / zL)  &
           * (cos(twoPi * x(1) / xL))**2)

         y =  y + 16.0_WP * twoPi / zL   &
           *  cos(twoPi * x(3) / zL)     &
           *  sin(twoPi * x(3) / zL)     &
           * (cos(twoPi * x(1) / xL))**2 &
           * (cos(twoPi * x(2) / yL))**2

      end if
      case (VIS_GRAD)
      if (component .eq. 0) then

         y =   1.0_WP /((xL**3)*(yL**2)*(zL**2)) * onePi**3 &
           *   (-8.0_WP*(yL**2)*(zL**2) + xL**2*(-8.0_WP*yL**2 - 8.0_WP*zL**2)) &
           *   cos(twoPi * x(1) / xL) * cos(twoPi * x(2) / yL) * cos(twoPi * x(3) / zL)

      else if (component .eq. 1) then

         y =   1.0_WP /((xL**2)*(yL**3)*(zL**2)) * onePi**3 &
           *   (8.0_WP*(yL**2)*(zL**2) + xL**2*(8.0_WP*yL**2 + 8.0_WP*zL**2)) &
           *   sin(twoPi * x(1) / xL) * sin(twoPi * x(2) / yL) * cos(twoPi * x(3) / zL)

      else if (component .eq. 2) then

         y =   1.0_WP /((xL**2)*(yL**2)*(zL**3)) * onePi**3 &
           *   (8.0_WP*(yL**2)*(zL**2) + xL**2*(8.0_WP*yL**2 + 8.0_WP*zL**2)) &
           *   sin(twoPi * x(1) / xL) * cos(twoPi * x(2) / yL) * sin(twoPi * x(3) / zL)

      end if
      case default
         IB_ABORT("unknown flag")
      end select

      end associate
      return
   end function fcn

end module exactsolution

! vim: set ts=3 sw=3 sts=3:
