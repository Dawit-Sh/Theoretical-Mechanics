!> Free fall: y'' = -g from y(0) = 10 m at rest, integrated with the shared RK4
!> and checked against the exact parabola.
module free_fall_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: g = 9.81_dp
  real(dp), parameter :: y0 = 10.0_dp, v0 = 0.0_dp
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(2)
    dudt(2) = -g
  end subroutine rhs
end module free_fall_model

program free_fall
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_abs, check_summary
  use free_fall_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  integer, parameter :: nsteps = 2000, every = 10
  real(dp) :: u(2), t, err_y, err_v
  integer :: i, ut, ur

  t = 0
  u = [y0, v0]
  err_y = 0
  err_v = 0
  call csv_open(ut, 'free_fall_rk4.csv', 't,y,v')
  call csv_row(ut, [t, u])
  do i = 1, nsteps
    call rk4_step(rhs, t, u, h)
    t = i*h
    err_y = max(err_y, abs(u(1) - (y0 + v0*t - g*t**2/2)))
    err_v = max(err_v, abs(u(2) - (v0 - g*t)))
    if (mod(i, every) == 0) call csv_row(ut, [t, u])
  end do
  call csv_close(ut)

  call csv_open(ur, 'free_fall_results.csv', 'name,value')
  call result_put(ur, 'y_end', u(1))
  call result_put(ur, 'v_end', u(2))
  call result_put(ur, 'max_err_y', err_y)
  call result_put(ur, 'max_err_v', err_v)
  call csv_close(ur)

  ! RK4 is exact for a quadratic in t, so only rounding error is left.
  call check_abs('y(2 s) against y0 - g t^2/2', u(1), y0 + v0*t - g*t**2/2, 1.0e-12_dp)
  call check_abs('v(2 s) against -g t', u(2), v0 - g*t, 1.0e-12_dp)
  call check_abs('largest error in y over the run', err_y, 0.0_dp, 1.0e-12_dp)
  call check_summary('free_fall')
end program free_fall
