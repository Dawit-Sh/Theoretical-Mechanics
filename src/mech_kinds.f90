!> Real kind and a few constants shared by every program.
module mech_kinds
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  public :: dp, pi, twopi

  integer, parameter :: dp = real64
  real(dp), parameter :: pi = 3.141592653589793238462643383279502884_dp
  real(dp), parameter :: twopi = 2*pi
end module mech_kinds
