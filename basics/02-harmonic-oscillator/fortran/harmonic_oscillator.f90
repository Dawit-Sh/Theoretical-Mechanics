!> Harmonic oscillator x'' = -w0^2 x, integrated with the shared RK4 and checked
!> against x = cos(w0 t) and against energy conservation.
module harmonic_oscillator_model
  use mech_kinds, only: dp, twopi
  implicit none
  real(dp), parameter :: w0 = twopi          ! one oscillation per second
  real(dp), parameter :: x0 = 1.0_dp, v0 = 0.0_dp
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(2)
    dudt(2) = -w0**2*u(1)
  end subroutine rhs

  pure function energy(u) result(e)
    real(dp), intent(in) :: u(2)
    real(dp) :: e
    e = u(2)**2/2 + w0**2*u(1)**2/2
  end function energy
end module harmonic_oscillator_model

program harmonic_oscillator
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_abs, check_below, check_summary
  use harmonic_oscillator_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  integer, parameter :: nsteps = 5000, every = 10
  real(dp) :: u(2), t, e0, err_x, drift
  integer :: i, ut, ur

  t = 0
  u = [x0, v0]
  e0 = energy(u)
  err_x = 0
  drift = 0
  call csv_open(ut, 'harmonic_oscillator_rk4.csv', 't,x,v,E')
  call csv_row(ut, [t, u, e0])
  do i = 1, nsteps
    call rk4_step(rhs, t, u, h)
    t = i*h
    err_x = max(err_x, abs(u(1) - x0*cos(w0*t)))
    drift = max(drift, abs(energy(u) - e0)/e0)
    if (mod(i, every) == 0) call csv_row(ut, [t, u, energy(u)])
  end do
  call csv_close(ut)

  call csv_open(ur, 'harmonic_oscillator_results.csv', 'name,value')
  call result_put(ur, 'x_end', u(1))
  call result_put(ur, 'v_end', u(2))
  call result_put(ur, 'max_err_x', err_x)
  call result_put(ur, 'energy_drift', drift)
  call csv_close(ur)

  ! Global RK4 error here is about T w0^5 h^4 / 120 ~ 4e-10.
  call check_abs('x(5 s) against cos(w0 t)', u(1), x0*cos(w0*t), 1.0e-8_dp)
  call check_abs('v(5 s) against -w0 sin(w0 t)', u(2), -x0*w0*sin(w0*t), 1.0e-7_dp)
  call check_below('largest error in x over the run', err_x, 1.0e-8_dp)
  call check_below('largest relative energy change', drift, 1.0e-8_dp)
  call check_summary('harmonic_oscillator')
end program harmonic_oscillator
