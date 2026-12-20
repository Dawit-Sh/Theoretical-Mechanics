!> Symplectic against non-symplectic integrators over a long run: a Kepler orbit
!> (GM = a = 1, e = 0.5, period 2 pi) followed for 100 000 orbits with
!>   * classic RK4, fixed step (not symplectic)
!>   * Dormand-Prince 5(4), adaptive (not symplectic)
!>   * Stormer-Verlet (leapfrog), fixed step, 2nd order, symplectic
!>   * Yoshida's 4th order, fixed step, symplectic
!> The relative energy error is recorded as its largest value over windows of
!> orbits that end at log-spaced orbit counts.
module symplectic_vs_rk_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: ecc = 0.5_dp
contains
  !> First-order form u = (x, y, vx, vy) for the Runge-Kutta methods.
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    real(dp) :: r, r3
    r = sqrt(u(1)**2 + u(2)**2)
    r3 = r*r*r
    dudt(1) = u(3)
    dudt(2) = u(4)
    dudt(3) = -u(1)/r3
    dudt(4) = -u(2)/r3
  end subroutine rhs

  !> Acceleration for the symplectic methods.
  subroutine accel(q, a)
    real(dp), intent(in) :: q(:)
    real(dp), intent(out) :: a(:)
    real(dp) :: r, r3
    r = sqrt(q(1)**2 + q(2)**2)
    r3 = r*r*r
    a(1) = -q(1)/r3
    a(2) = -q(2)/r3
  end subroutine accel

  pure function energy(q, v) result(e)
    real(dp), intent(in) :: q(2), v(2)
    real(dp) :: e
    e = (v(1)**2 + v(2)**2)/2 - 1/sqrt(q(1)**2 + q(2)**2)
  end function energy

  pure function angmom(q, v) result(l)
    real(dp), intent(in) :: q(2), v(2)
    real(dp) :: l
    l = q(1)*v(2) - q(2)*v(1)
  end function angmom
end module symplectic_vs_rk_model

program symplectic_vs_rk
  use mech_kinds, only: dp, twopi
  use mech_integrators, only: rk4_step, dopri5, leapfrog_step, yoshida4_step, &
                              dopri5_accepted, dopri5_rejected
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_below, check_above, check_true, check_summary
  use symplectic_vs_rk_model
  implicit none

  integer, parameter :: norbits = 100000, nper = 200     ! fixed steps per orbit
  real(dp), parameter :: rtol = 1.0e-9_dp, atol = 1.0e-9_dp
  integer, parameter :: maxs = 60
  integer :: samples(maxs), ns, j, k, i, m, ut, ur, next
  real(dp) :: err(maxs, 4), lerr(2), q(2), v(2), u(4), q0(2), v0(2), e0, l0, h, t, hd, win
  real(dp) :: slope, sx, sy, sxx, sxy, x, yv, ratio(4), dp_steps
  integer :: nfit
  character(len=*), parameter :: names(4) = [character(len=9) :: 'rk4', 'dopri5', 'leapfrog', 'yoshida4']

  ! Log-spaced orbit counts, ten per decade: 1, 2, 3, 4, 5, 6, 8, 10, 13, ...
  ns = 0
  do j = 0, 50
    k = nint(10.0_dp**(j/10.0_dp))
    if (ns == 0) then
      ns = 1
      samples(ns) = k
    else if (k > samples(ns)) then
      ns = ns + 1
      samples(ns) = k
    end if
  end do

  q0 = [1 - ecc, 0.0_dp]
  v0 = [0.0_dp, sqrt((1 + ecc)/(1 - ecc))]
  e0 = energy(q0, v0)
  l0 = angmom(q0, v0)
  h = twopi/nper

  lerr = 0
  do m = 1, 4
    q = q0
    v = v0
    u = [q0, v0]
    t = 0
    hd = h
    next = 1
    win = 0
    dopri5_accepted = 0
    dopri5_rejected = 0
    do k = 1, norbits
      select case (m)
      case (1)
        do i = 1, nper
          call rk4_step(rhs, 0.0_dp, u, h)
          win = max(win, abs((energy(u(1:2), u(3:4)) - e0)/e0))
        end do
      case (2)
        ! adaptive: energy at the end of every orbit
        call dopri5(rhs, t, u, k*twopi, rtol, atol, hd)
        win = max(win, abs((energy(u(1:2), u(3:4)) - e0)/e0))
      case (3)
        do i = 1, nper
          call leapfrog_step(accel, q, v, h)
          win = max(win, abs((energy(q, v) - e0)/e0))
        end do
        lerr(1) = max(lerr(1), abs((angmom(q, v) - l0)/l0))
      case (4)
        do i = 1, nper
          call yoshida4_step(accel, q, v, h)
          win = max(win, abs((energy(q, v) - e0)/e0))
        end do
        lerr(2) = max(lerr(2), abs((angmom(q, v) - l0)/l0))
      end select
      if (k == samples(next)) then
        err(next, m) = win
        win = 0
        next = next + 1
      end if
    end do
    if (m == 2) then
      dp_steps = real(dopri5_accepted, dp)/norbits
      write (*, '(a, f8.2, a, i0)') 'Dormand-Prince: ', dp_steps, &
        ' accepted steps per orbit, rejected ', dopri5_rejected
    end if
  end do

  call csv_open(ut, 'symplectic_vs_rk_energy.csv', 'orbits,rk4,dopri5,leapfrog,yoshida4')
  do j = 1, ns
    call csv_row(ut, [real(samples(j), dp), err(j, :)])
  end do
  call csv_close(ut)

  ! Growth: error in the last window over the error in the window ending at 100 orbits.
  do m = 1, 4
    ratio(m) = err(ns, m)/err(findloc(samples(1:ns), 100, 1), m)
  end do
  ! RK4: least-squares slope of log(error) against log(orbits) from 100 orbits on.
  sx = 0; sy = 0; sxx = 0; sxy = 0; nfit = 0
  do j = 1, ns
    if (samples(j) < 100) cycle
    ! a window's largest error over the orbits it covers, for a linear drift, is
    ! the error at its last orbit, so fit against the window's end
    x = log10(real(samples(j), dp))
    yv = log10(err(j, 1))
    sx = sx + x; sy = sy + yv; sxx = sxx + x*x; sxy = sxy + x*yv
    nfit = nfit + 1
  end do
  slope = (nfit*sxy - sx*sy)/(nfit*sxx - sx**2)

  call csv_open(ur, 'symplectic_vs_rk_results.csv', 'name,value')
  do m = 1, 4
    call result_put(ur, trim(names(m))//'_final', err(ns, m))
    call result_put(ur, trim(names(m))//'_growth', ratio(m))
    call result_put(ur, trim(names(m))//'_first_decade', maxval(err(1:findloc(samples(1:ns), 10, 1), m)))
    call result_put(ur, trim(names(m))//'_last_decade', &
                    maxval(err(findloc(samples(1:ns), 10000, 1) + 1:ns, m)))
  end do
  call result_put(ur, 'rk4_slope', slope)
  call result_put(ur, 'leapfrog_l_drift', lerr(1))
  call result_put(ur, 'yoshida4_l_drift', lerr(2))
  call result_put(ur, 'dopri5_steps_per_orbit', dp_steps)
  call csv_close(ur)

  call check_above('RK4: energy error grows (last window / window at 100 orbits)', ratio(1), 100.0_dp)
  call check_true('RK4: log-log slope of the energy error is about 1 (linear drift)', &
                  abs(slope - 1) < 0.1_dp)
  call check_above('Dormand-Prince: energy error grows (last window / window at 100 orbits)', &
                   ratio(2), 100.0_dp)
  call check_below('leapfrog: last decade / first decade of the energy error (bounded)', &
                   maxval(err(findloc(samples(1:ns), 10000, 1) + 1:ns, 3)) &
                   /maxval(err(1:findloc(samples(1:ns), 10, 1), 3)), 1.5_dp)
  call check_below('Yoshida 4: last decade / first decade of the energy error (bounded)', &
                   maxval(err(findloc(samples(1:ns), 10000, 1) + 1:ns, 4)) &
                   /maxval(err(1:findloc(samples(1:ns), 10, 1), 4)), 1.5_dp)
  call check_below('leapfrog: angular momentum, largest relative change', lerr(1), 1.0e-10_dp)
  call check_below('Yoshida 4: angular momentum, largest relative change', lerr(2), 1.0e-10_dp)
  write (*, '(a, f8.4)') 'RK4 slope: ', slope
  write (*, '(a, 4es12.4)') 'final window errors (rk4, dopri5, leapfrog, yoshida4): ', err(ns, :)
  call check_summary('symplectic_vs_rk')
end program symplectic_vs_rk
