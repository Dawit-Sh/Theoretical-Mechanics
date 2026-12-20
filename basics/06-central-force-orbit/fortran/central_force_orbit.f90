!> Kepler orbit, r'' = -mu r / |r|^3, with mu = a = 1 and e = 0.3, started at
!> perihelion. Checked against what must stay constant (energy, angular momentum,
!> the Runge-Lenz vector) and against Kepler's third law for the period.
module central_force_orbit_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: mu = 1.0_dp, a = 1.0_dp, ecc = 0.3_dp
contains
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    real(dp) :: r3
    r3 = sqrt(u(1)**2 + u(2)**2)**3
    dudt(1) = u(3)
    dudt(2) = u(4)
    dudt(3) = -mu*u(1)/r3
    dudt(4) = -mu*u(2)/r3
  end subroutine rhs

  !> Energy, angular momentum and Runge-Lenz vector (per unit mass).
  pure subroutine invariants(u, e, lz, ax, ay)
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: e, lz, ax, ay
    real(dp) :: r
    r = sqrt(u(1)**2 + u(2)**2)
    e = (u(3)**2 + u(4)**2)/2 - mu/r
    lz = u(1)*u(4) - u(2)*u(3)
    ! A = v x L - mu r_hat, with L along z
    ax = u(4)*lz - mu*u(1)/r
    ay = -u(3)*lz - mu*u(2)/r
  end subroutine invariants
end module central_force_orbit_model

program central_force_orbit
  use mech_kinds, only: dp, pi
  use mech_integrators, only: rk4_step, dopri5
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_abs, check_below, check_summary
  use central_force_orbit_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp, tend = 12.0_dp
  integer, parameter :: every = 10
  real(dp) :: u(4), uold(4), w(4), t, tw, hw, e0, l0, e, lz, ax, ay
  real(dp) :: de, dl, da, dang, tperi, s, period_exact
  integer :: i, nsteps, ut, ur

  nsteps = nint(tend/h)
  period_exact = 2*pi*sqrt(a**3/mu)
  ! perihelion on +x, velocity along +y
  u = [a*(1 - ecc), 0.0_dp, 0.0_dp, sqrt(mu*(1 + ecc)/(a*(1 - ecc)))]
  w = u
  t = 0
  call invariants(u, e0, l0, ax, ay)
  de = 0
  dl = 0
  da = 0
  dang = 0
  tperi = -1
  call csv_open(ut, 'central_force_orbit_rk4.csv', 't,x,y,vx,vy,E,Lz')
  call csv_row(ut, [t, u, e0, l0])
  do i = 1, nsteps
    uold = u
    call rk4_step(rhs, t, u, h)
    t = i*h
    call invariants(u, e, lz, ax, ay)
    de = max(de, abs(e - e0)/abs(e0))
    dl = max(dl, abs(lz - l0)/abs(l0))
    da = max(da, abs(sqrt(ax**2 + ay**2) - mu*ecc))
    dang = max(dang, abs(atan2(ay, ax)))
    ! Back at perihelion: y goes from - to + on the +x side. Linear interpolation
    ! of y is enough for a check at 1e-6; the Julia side does the same.
    if (tperi < 0 .and. uold(2) < 0 .and. u(2) >= 0 .and. u(1) > 0) then
      s = uold(2)/(uold(2) - u(2))
      tperi = (i - 1)*h + s*h
    end if
    if (mod(i, every) == 0) call csv_row(ut, [t, u, e, lz])
  end do
  call csv_close(ut)

  ! The same orbit with the adaptive Dormand-Prince, one period.
  tw = 0
  hw = 1.0e-3_dp
  call dopri5(rhs, tw, w, period_exact, 1.0e-12_dp, 1.0e-13_dp, hw)

  call csv_open(ur, 'central_force_orbit_results.csv', 'name,value')
  call result_put(ur, 'energy_drift', de)
  call result_put(ur, 'lz_drift', dl)
  call result_put(ur, 'runge_lenz_size_err', da)
  call result_put(ur, 'runge_lenz_angle', dang)
  call result_put(ur, 'period', tperi)
  call result_put(ur, 'dopri5_return_err', maxval(abs(w - [a*(1 - ecc), 0.0_dp, 0.0_dp, &
                                                           sqrt(mu*(1 + ecc)/(a*(1 - ecc)))])))
  call csv_close(ur)

  call check_below('RK4, largest relative energy change', de, 1.0e-9_dp)
  call check_below('RK4, largest relative change in L', dl, 1.0e-9_dp)
  call check_below('RK4, Runge-Lenz size against mu e', da, 1.0e-9_dp)
  call check_below('RK4, Runge-Lenz direction (rad from +x)', dang, 1.0e-9_dp)
  call check_rel('period against 2 pi sqrt(a^3 / mu)', tperi, period_exact, 1.0e-6_dp)
  call check_below('Dormand-Prince, back at the start after one period', &
                   maxval(abs(w - [a*(1 - ecc), 0.0_dp, 0.0_dp, sqrt(mu*(1 + ecc)/(a*(1 - ecc)))])), &
                   1.0e-9_dp)
  call check_summary('central_force_orbit')
end program central_force_orbit
