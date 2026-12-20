!> Special functions and small numerical tools used by several problems.
!> julia/common.jl has the same algorithms, line for line.
module mech_special
  use mech_kinds, only: dp, pi
  implicit none
  private
  public :: agm, ellipk, jacobi_sncndn, func_t, bisect, simpson

  abstract interface
    function func_t(x) result(y)
      import :: dp
      real(dp), intent(in) :: x
      real(dp) :: y
    end function func_t
  end interface

contains

  !> Arithmetic-geometric mean of a and b.
  pure function agm(a0, b0) result(a)
    real(dp), intent(in) :: a0, b0
    real(dp) :: a, b, an
    integer :: i
    a = a0
    b = b0
    do i = 1, 60
      an = (a + b)/2
      b = sqrt(a*b)
      a = an
      if (abs(a - b) <= 1.0e-16_dp*a) exit
    end do
  end function agm

  !> Complete elliptic integral of the first kind, K(m), with parameter m = k^2.
  pure function ellipk(m) result(k)
    real(dp), intent(in) :: m
    real(dp) :: k
    k = pi/(2*agm(1.0_dp, sqrt(1 - m)))
  end function ellipk

  !> Jacobi elliptic functions sn, cn, dn of u with parameter m = k^2, 0 <= m < 1,
  !> by the descending Landen (AGM) scheme of Abramowitz and Stegun 16.4.
  pure subroutine jacobi_sncndn(u, m, sn, cn, dn)
    real(dp), intent(in) :: u, m
    real(dp), intent(out) :: sn, cn, dn
    integer, parameter :: nmax = 40
    real(dp) :: a(0:nmax), c(0:nmax), b, an, phi
    integer :: n, j

    a(0) = 1
    b = sqrt(1 - m)
    c(0) = sqrt(m)
    n = 0
    do while (abs(c(n)) > 1.0e-16_dp .and. n < nmax)
      an = (a(n) + b)/2
      c(n + 1) = (a(n) - b)/2
      b = sqrt(a(n)*b)
      n = n + 1
      a(n) = an
    end do
    phi = 2.0_dp**n*a(n)*u
    do j = n, 1, -1
      phi = (phi + asin(c(j)/a(j)*sin(phi)))/2
    end do
    sn = sin(phi)
    cn = cos(phi)
    ! dn > 0 for real u. The textbook dn = cos(phi0) / cos(phi1 - phi0) is 0/0 where
    ! cn = 0 (u = K), so use dn^2 = 1 - m sn^2 = (1 - m) + m cn^2, with no cancellation.
    dn = sqrt((1 - m) + m*cn**2)
  end subroutine jacobi_sncndn

  !> Root of f in [a, b] by bisection; f(a) and f(b) must differ in sign.
  function bisect(f, a0, b0, tol) result(x)
    procedure(func_t) :: f
    real(dp), intent(in) :: a0, b0, tol
    real(dp) :: x, a, b, fa, fx
    integer :: i
    a = a0
    b = b0
    fa = f(a)
    do i = 1, 200
      x = (a + b)/2
      if (b - a <= tol) exit
      fx = f(x)
      if (fx == 0.0_dp) exit
      if (sign(1.0_dp, fx) == sign(1.0_dp, fa)) then
        a = x
        fa = fx
      else
        b = x
      end if
    end do
  end function bisect

  !> Composite Simpson rule on [a, b] with n intervals (n is rounded up to even).
  function simpson(f, a, b, n0) result(s)
    procedure(func_t) :: f
    real(dp), intent(in) :: a, b
    integer, intent(in) :: n0
    real(dp) :: s, h
    integer :: i, n
    n = n0 + mod(n0, 2)
    h = (b - a)/n
    s = f(a) + f(b)
    do i = 1, n - 1, 2
      s = s + 4*f(a + i*h)
    end do
    do i = 2, n - 2, 2
      s = s + 2*f(a + i*h)
    end do
    s = s*h/3
  end function simpson

end module mech_special
