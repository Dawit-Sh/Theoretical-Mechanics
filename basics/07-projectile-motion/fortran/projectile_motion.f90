!> Projectile without air resistance, launched at 20 m/s and 45 degrees. The landing
!> and the top of the arc are found inside an RK4 step by cubic Hermite
!> interpolation, which is exact here because y(t) is a quadratic.
module projectile_motion_model
  use mech_kinds, only: dp, pi
  implicit none
  real(dp), parameter :: g = 9.81_dp, speed = 20.0_dp, angle = pi/4
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(3)
    dudt(2) = u(4)
    dudt(3) = 0
    dudt(4) = -g
  end subroutine rhs

  !> Cubic Hermite interpolant through (ya, da) at s = 0 and (yb, db) at s = 1, step h.
  pure function hermite(s, ya, da, yb, db, h) result(y)
    real(dp), intent(in) :: s, ya, da, yb, db, h
    real(dp) :: y
    y = (2*s**3 - 3*s**2 + 1)*ya + (s**3 - 2*s**2 + s)*h*da &
        + (-2*s**3 + 3*s**2)*yb + (s**3 - s**2)*h*db
  end function hermite

  !> Zero of the Hermite interpolant in [0, 1] by bisection (ya and yb differ in sign).
  pure function hermite_root(ya, da, yb, db, h) result(s)
    real(dp), intent(in) :: ya, da, yb, db, h
    real(dp) :: s, a, b, fa, fs
    integer :: i
    a = 0
    b = 1
    fa = ya
    do i = 1, 60
      s = (a + b)/2
      fs = hermite(s, ya, da, yb, db, h)
      if (sign(1.0_dp, fs) == sign(1.0_dp, fa)) then
        a = s
        fa = fs
      else
        b = s
      end if
    end do
    s = (a + b)/2
  end function hermite_root
end module projectile_motion_model

program projectile_motion
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_summary
  use projectile_motion_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  real(dp) :: u(4), uold(4), t, s, t_land, x_land, t_top, y_top
  integer :: i, ut, ur

  u = [0.0_dp, 0.0_dp, speed*cos(angle), speed*sin(angle)]
  t = 0
  t_top = -1
  call csv_open(ut, 'projectile_motion_rk4.csv', 't,x,y,vx,vy')
  call csv_row(ut, [t, u])
  i = 0
  do
    uold = u
    call rk4_step(rhs, t, u, h)
    i = i + 1
    t = i*h
    if (t_top < 0 .and. uold(4) > 0 .and. u(4) <= 0) then
      ! vy is linear in t, so linear interpolation finds the top exactly
      s = uold(4)/(uold(4) - u(4))
      t_top = (i - 1)*h + s*h
      y_top = hermite(s, uold(2), uold(4), u(2), u(4), h)
    end if
    if (u(2) < 0) then
      s = hermite_root(uold(2), uold(4), u(2), u(4), h)
      t_land = (i - 1)*h + s*h
      x_land = uold(1) + s*(u(1) - uold(1))
      exit
    end if
    if (mod(i, 10) == 0) call csv_row(ut, [t, u])
  end do
  call csv_row(ut, [t_land, x_land, 0.0_dp, speed*cos(angle), speed*sin(angle) - g*t_land])
  call csv_close(ut)

  call csv_open(ur, 'projectile_motion_results.csv', 'name,value')
  call result_put(ur, 't_land', t_land)
  call result_put(ur, 'x_land', x_land)
  call result_put(ur, 't_top', t_top)
  call result_put(ur, 'y_top', y_top)
  call csv_close(ur)

  call check_rel('flight time against 2 v sin(a) / g', t_land, 2*speed*sin(angle)/g, 1.0e-12_dp)
  call check_rel('range against v^2 sin(2a) / g', x_land, speed**2*sin(2*angle)/g, 1.0e-12_dp)
  call check_rel('time to the top against v sin(a) / g', t_top, speed*sin(angle)/g, 1.0e-12_dp)
  call check_rel('height of the top against (v sin a)^2 / 2g', y_top, (speed*sin(angle))**2/(2*g), 1.0e-12_dp)
  call check_summary('projectile_motion')
end program projectile_motion
