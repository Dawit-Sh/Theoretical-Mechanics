!> Damped oscillator x'' + 2 zeta w0 x' + w0^2 x = 0 (under-damped), integrated with
!> the shared RK4. A third variable W(t) collects the work done by friction, so
!> E + W must stay equal to the starting energy.
module damped_oscillator_model
  use mech_kinds, only: dp, twopi
  implicit none
  real(dp), parameter :: w0 = twopi, zeta = 0.08_dp
  real(dp), parameter :: x0 = 1.0_dp, v0 = 0.0_dp
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(2)
    dudt(2) = -2*zeta*w0*u(2) - w0**2*u(1)
    dudt(3) = 2*zeta*w0*u(2)**2          ! power lost to friction
  end subroutine rhs

  pure function energy(u) result(e)
    real(dp), intent(in) :: u(:)
    real(dp) :: e
    e = u(2)**2/2 + w0**2*u(1)**2/2
  end function energy

  !> Exact under-damped solution for x(0) = x0, v(0) = 0.
  pure function x_exact(t) result(x)
    real(dp), intent(in) :: t
    real(dp) :: x, wd
    wd = w0*sqrt(1 - zeta**2)
    x = x0*exp(-zeta*w0*t)*(cos(wd*t) + zeta*w0/wd*sin(wd*t))
  end function x_exact
end module damped_oscillator_model

program damped_oscillator
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_abs, check_below, check_summary
  use damped_oscillator_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  integer, parameter :: nsteps = 10000, every = 10
  real(dp) :: u(3), t, e0, err_x, budget
  integer :: i, ut, ur

  t = 0
  u = [x0, v0, 0.0_dp]
  e0 = energy(u)
  err_x = 0
  budget = 0
  call csv_open(ut, 'damped_oscillator_rk4.csv', 't,x,v,E,W')
  call csv_row(ut, [t, u(1:2), e0, u(3)])
  do i = 1, nsteps
    call rk4_step(rhs, t, u, h)
    t = i*h
    err_x = max(err_x, abs(u(1) - x_exact(t)))
    budget = max(budget, abs(energy(u) + u(3) - e0)/e0)
    if (mod(i, every) == 0) call csv_row(ut, [t, u(1:2), energy(u), u(3)])
  end do
  call csv_close(ut)

  call csv_open(ur, 'damped_oscillator_results.csv', 'name,value')
  call result_put(ur, 'x_end', u(1))
  call result_put(ur, 'max_err_x', err_x)
  call result_put(ur, 'energy_budget', budget)
  call result_put(ur, 'energy_end', energy(u))
  call csv_close(ur)

  call check_abs('x(10 s) against the exact solution', u(1), x_exact(t), 1.0e-9_dp)
  call check_below('largest error in x over the run', err_x, 1.0e-8_dp)
  call check_below('energy + friction work, largest relative change', budget, 1.0e-8_dp)
  call check_summary('damped_oscillator')
end program damped_oscillator
