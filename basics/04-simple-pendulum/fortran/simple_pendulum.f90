!> Simple pendulum with the full sin(theta), released from 0.8 rad. The period is
!> measured from the zero crossings and checked against the exact 4 K(m) / w0,
!> with m = sin^2(theta0 / 2) and K the complete elliptic integral.
module simple_pendulum_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: g = 9.81_dp, l = 1.0_dp
  real(dp), parameter :: theta0 = 0.8_dp
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(2)
    dudt(2) = -(g/l)*sin(u(1))
  end subroutine rhs

  pure function energy(u) result(e)
    real(dp), intent(in) :: u(:)
    real(dp) :: e
    e = u(2)**2/2 + (g/l)*(1 - cos(u(1)))
  end function energy

  !> Fraction s in [0, 1] of a step where the cubic Hermite interpolant through
  !> (ya, da) and (yb, db) crosses zero; ya and yb have opposite signs.
  pure function hermite_root(ya, da, yb, db, h) result(s)
    real(dp), intent(in) :: ya, da, yb, db, h
    real(dp) :: s, a, b, fa, fs
    integer :: i
    a = 0
    b = 1
    fa = ya
    do i = 1, 60
      s = (a + b)/2
      fs = (2*s**3 - 3*s**2 + 1)*ya + (s**3 - 2*s**2 + s)*h*da &
           + (-2*s**3 + 3*s**2)*yb + (s**3 - s**2)*h*db
      if (sign(1.0_dp, fs) == sign(1.0_dp, fa)) then
        a = s
        fa = fs
      else
        b = s
      end if
    end do
    s = (a + b)/2
  end function hermite_root
end module simple_pendulum_model

program simple_pendulum
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_special, only: ellipk
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_summary
  use simple_pendulum_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  integer, parameter :: nsteps = 10000, every = 10
  real(dp) :: u(2), uold(2), t, e0, drift, tc(20), period, period_exact, w0
  integer :: i, nc, ut, ur

  w0 = sqrt(g/l)
  period_exact = 4*ellipk(sin(theta0/2)**2)/w0
  t = 0
  u = [theta0, 0.0_dp]
  e0 = energy(u)
  drift = 0
  nc = 0
  call csv_open(ut, 'simple_pendulum_rk4.csv', 't,theta,omega,E')
  call csv_row(ut, [t, u, e0])
  do i = 1, nsteps
    uold = u
    call rk4_step(rhs, t, u, h)
    t = i*h
    drift = max(drift, abs(energy(u) - e0)/e0)
    ! Downward crossings of theta = 0 (theta goes from + to -) are one period apart.
    if (uold(1) > 0 .and. u(1) <= 0 .and. nc < size(tc)) then
      nc = nc + 1
      tc(nc) = (i - 1)*h + h*hermite_root(uold(1), uold(2), u(1), u(2), h)
    end if
    if (mod(i, every) == 0) call csv_row(ut, [t, u, energy(u)])
  end do
  call csv_close(ut)
  period = (tc(nc) - tc(1))/(nc - 1)

  call csv_open(ur, 'simple_pendulum_results.csv', 'name,value')
  call result_put(ur, 'period', period)
  call result_put(ur, 'period_exact', period_exact)
  call result_put(ur, 'first_crossing', tc(1))
  call result_put(ur, 'energy_drift', drift)
  call csv_close(ur)

  call check_rel('period against 4 K(m) / w0', period, period_exact, 1.0e-9_dp)
  call check_rel('first crossing against a quarter period', tc(1), period_exact/4, 1.0e-9_dp)
  call check_below('largest relative energy change', drift, 1.0e-9_dp)
  call check_summary('simple_pendulum')
end program simple_pendulum
