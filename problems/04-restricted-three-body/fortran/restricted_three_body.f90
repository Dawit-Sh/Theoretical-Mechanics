!> Circular restricted three-body problem in the rotating frame.
!>
!> Units: the two primaries are 1 apart, their total mass is 1 and they turn at
!> angular speed 1. The Sun (mass 1 - mu) sits at (-mu, 0), Jupiter (mass mu) at
!> (1 - mu, 0). A test body obeys
!>     x'' - 2 y' = dOmega/dx,   y'' + 2 x' = dOmega/dy,
!>     Omega = (x^2 + y^2)/2 + (1 - mu)/r1 + mu/r2,
!> and the Jacobi constant C = 2 Omega - v^2 stays fixed.
!>
!> The program finds the five Lagrange points, follows a tadpole and a horseshoe
!> orbit near L4 for Sun-Jupiter, finds Routh's critical mass ratio from the
!> Hessian of Omega at L4, and measures how a tiny push at L4 grows just above it.
module restricted_three_body_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: mu_sj = 9.54e-4_dp     ! Sun-Jupiter mass ratio
  real(dp) :: mu = mu_sj                        ! the mass ratio in use
contains

  pure function omega(x, y) result(o)
    real(dp), intent(in) :: x, y
    real(dp) :: o, r1, r2
    r1 = sqrt((x + mu)**2 + y**2)
    r2 = sqrt((x - 1 + mu)**2 + y**2)
    o = (x**2 + y**2)/2 + (1 - mu)/r1 + mu/r2
  end function omega

  pure subroutine omega_grad(x, y, ox, oy)
    real(dp), intent(in) :: x, y
    real(dp), intent(out) :: ox, oy
    real(dp) :: r1c, r2c
    r1c = sqrt((x + mu)**2 + y**2)**3
    r2c = sqrt((x - 1 + mu)**2 + y**2)**3
    ox = x - (1 - mu)*(x + mu)/r1c - mu*(x - 1 + mu)/r2c
    oy = y - (1 - mu)*y/r1c - mu*y/r2c
  end subroutine omega_grad

  !> Second derivatives of Omega, from the general formulas.
  pure subroutine omega_hess(x, y, oxx, oyy, oxy)
    real(dp), intent(in) :: x, y
    real(dp), intent(out) :: oxx, oyy, oxy
    real(dp) :: r1, r2, a1, a2
    r1 = sqrt((x + mu)**2 + y**2)
    r2 = sqrt((x - 1 + mu)**2 + y**2)
    a1 = (1 - mu)/r1**3
    a2 = mu/r2**3
    oxx = 1 - a1 - a2 + 3*a1*(x + mu)**2/r1**2 + 3*a2*(x - 1 + mu)**2/r2**2
    oyy = 1 - a1 - a2 + 3*a1*y**2/r1**2 + 3*a2*y**2/r2**2
    oxy = 3*a1*(x + mu)*y/r1**2 + 3*a2*(x - 1 + mu)*y/r2**2
  end subroutine omega_hess

  !> State u = (x, y, vx, vy) in the rotating frame.
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    real(dp) :: ox, oy
    call omega_grad(u(1), u(2), ox, oy)
    dudt(1) = u(3)
    dudt(2) = u(4)
    dudt(3) = ox + 2*u(4)
    dudt(4) = oy - 2*u(3)
  end subroutine rhs

  pure function jacobi(u) result(c)
    real(dp), intent(in) :: u(:)
    real(dp) :: c
    c = 2*omega(u(1), u(2)) - (u(3)**2 + u(4)**2)
  end function jacobi

  !> dOmega/dx on the x axis, for the collinear points.
  function omega_x_axis(x) result(ox)
    real(dp), intent(in) :: x
    real(dp) :: ox, oy
    call omega_grad(x, 0.0_dp, ox, oy)
  end function omega_x_axis

  !> L4 by Newton's method on grad Omega = 0, started near the triangle point;
  !> each step is capped at 0.05 so it cannot jump to another critical point.
  subroutine find_l4(x, y)
    real(dp), intent(out) :: x, y
    real(dp) :: ox, oy, oxx, oyy, oxy, det, dx, dy, step
    integer :: i
    x = 0.5_dp
    y = 0.85_dp
    do i = 1, 40
      call omega_grad(x, y, ox, oy)
      call omega_hess(x, y, oxx, oyy, oxy)
      det = oxx*oyy - oxy**2
      dx = -(oyy*ox - oxy*oy)/det
      dy = -(oxx*oy - oxy*ox)/det
      step = sqrt(dx**2 + dy**2)
      if (step > 0.05_dp) then
        dx = dx*0.05_dp/step
        dy = dy*0.05_dp/step
      end if
      x = x + dx
      y = y + dy
    end do
  end subroutine find_l4

  !> Discriminant b^2 - 4c of the characteristic equation at L4,
  !> lambda^4 + b lambda^2 + c = 0 with b = 4 - Oxx - Oyy, c = Oxx Oyy - Oxy^2.
  !> Positive: L4 is linearly stable (two pure frequencies). Sets the module mu.
  function l4_discriminant(m) result(d)
    real(dp), intent(in) :: m
    real(dp) :: d, x, y, oxx, oyy, oxy
    mu = m
    call find_l4(x, y)
    call omega_hess(x, y, oxx, oyy, oxy)
    d = (4 - oxx - oyy)**2 - 4*(oxx*oyy - oxy**2)
  end function l4_discriminant

  !> Largest real part of the roots lambda at L4 for the current mu.
  function l4_growth_rate() result(g)
    real(dp) :: g, x, y, oxx, oyy, oxy, b, c
    complex(dp) :: s, l2a, l2b
    call find_l4(x, y)
    call omega_hess(x, y, oxx, oyy, oxy)
    b = 4 - oxx - oyy
    c = oxx*oyy - oxy**2
    s = sqrt(cmplx(b**2 - 4*c, 0.0_dp, dp))
    l2a = (-b + s)/2
    l2b = (-b - s)/2
    g = max(abs(real(sqrt(l2a))), abs(real(sqrt(l2b))))
  end function l4_growth_rate

  !> Slope of the least-squares line through (x, y).
  pure function fit_slope(x, y) result(s)
    real(dp), intent(in) :: x(:), y(:)
    real(dp) :: s, xm, ym
    xm = sum(x)/size(x)
    ym = sum(y)/size(y)
    s = sum((x - xm)*(y - ym))/sum((x - xm)**2)
  end function fit_slope

end module restricted_three_body_model

program restricted_three_body
  use mech_kinds, only: dp, pi
  use mech_integrators, only: rk4_step, dopri5
  use mech_special, only: bisect
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_abs, check_below, check_above, check_rel, check_true, check_summary
  use restricted_three_body_model
  implicit none

  real(dp), parameter :: h = 2.0e-3_dp
  real(dp) :: lx(5), ly(5), lc(5), ox, oy, mu_routh, mu_routh_exact, rho
  real(dp) :: hill1, hill2, rate_fit(2), rate_theory(2), amp_max_stable, amp_halves(2)
  real(dp) :: drift_rk4(2), drift_dp(2), phmin(2), phmax(2)
  integer :: ur, k

  mu = mu_sj

  ! ---- Lagrange points -------------------------------------------------------
  lx(1) = bisect(omega_x_axis, -mu + 1.0e-3_dp, 1 - mu - 1.0e-6_dp, 1.0e-15_dp)
  lx(2) = bisect(omega_x_axis, 1 - mu + 1.0e-6_dp, 2.0_dp, 1.0e-15_dp)
  lx(3) = bisect(omega_x_axis, -2.0_dp, -mu - 1.0e-6_dp, 1.0e-15_dp)
  ly(1:3) = 0
  call find_l4(lx(4), ly(4))
  lx(5) = lx(4)
  ly(5) = -ly(4)
  call csv_open(ur, 'restricted_three_body_lpoints.csv', 'point,x,y,C')
  do k = 1, 5
    lc(k) = 2*omega(lx(k), ly(k))
    call csv_row(ur, [real(k, dp), lx(k), ly(k), lc(k)])
  end do
  call csv_close(ur)

  ! Hill-sphere series for the distance of L1 and L2 from Jupiter (Szebehely),
  ! rho = (mu / (3 (1 - mu)))^(1/3).
  rho = (mu/(3*(1 - mu)))**(1.0_dp/3)
  hill1 = rho - rho**2/3 - rho**3/9 - 23*rho**4/81
  hill2 = rho + rho**2/3 - rho**3/9 - 31*rho**4/81

  ! ---- tadpole and horseshoe orbits for Sun-Jupiter ---------------------------
  call orbit(1, 'restricted_three_body_tadpole.csv', 100.0_dp*pi/180, 1.0_dp, 600.0_dp)
  call orbit(2, 'restricted_three_body_horseshoe.csv', pi, 1.005_dp, 1600.0_dp)

  ! ---- Routh's critical mass ratio ---------------------------------------------
  mu_routh_exact = (1 - sqrt(23.0_dp/27))/2
  mu_routh = bisect(l4_discriminant, 0.03_dp, 0.05_dp, 1.0e-15_dp)

  ! ---- a push of 1e-8 at L4, just below and just above Routh's value ----------
  call growth(amp_max_stable, amp_halves, rate_fit, rate_theory)
  mu = mu_sj

  call csv_open(ur, 'restricted_three_body_results.csv', 'name,value')
  do k = 1, 5
    call result_put(ur, 'L'//achar(48 + k)//'_x', lx(k))
    call result_put(ur, 'L'//achar(48 + k)//'_y', ly(k))
    call result_put(ur, 'L'//achar(48 + k)//'_C', lc(k))
  end do
  call result_put(ur, 'hill_L1', hill1)
  call result_put(ur, 'hill_L2', hill2)
  call result_put(ur, 'tadpole_jacobi_drift_rk4', drift_rk4(1))
  call result_put(ur, 'horseshoe_jacobi_drift_rk4', drift_rk4(2))
  call result_put(ur, 'tadpole_jacobi_drift_dopri5', drift_dp(1))
  call result_put(ur, 'horseshoe_jacobi_drift_dopri5', drift_dp(2))
  call result_put(ur, 'tadpole_phi_min', phmin(1))
  call result_put(ur, 'tadpole_phi_max', phmax(1))
  call result_put(ur, 'horseshoe_phi_min', phmin(2))
  call result_put(ur, 'horseshoe_phi_max', phmax(2))
  call result_put(ur, 'mu_routh', mu_routh)
  call result_put(ur, 'stable_amplification', amp_max_stable)
  call result_put(ur, 'stable_amp_first_half', amp_halves(1))
  call result_put(ur, 'stable_amp_second_half', amp_halves(2))
  call result_put(ur, 'growth_rate_fit', rate_fit(2))
  call result_put(ur, 'growth_rate_theory', rate_theory(2))
  call csv_close(ur)

  do k = 1, 3
    call omega_grad(lx(k), 0.0_dp, ox, oy)
    call check_abs('dOmega/dx = 0 at L'//achar(48 + k), ox, 0.0_dp, 1.0e-12_dp)
  end do
  ! Newton at L4 is limited by rounding in grad Omega (about 1e-16) times the
  ! inverse Hessian, whose determinant (27/4) mu (1 - mu) is small: about 1e-13.
  call check_abs('L4 x against 1/2 - mu', lx(4), 0.5_dp - mu, 1.0e-13_dp)
  call check_abs('L4 y against sqrt(3)/2', ly(4), sqrt(3.0_dp)/2, 1.0e-13_dp)
  call check_rel('L1 distance from Jupiter against the Hill series', 1 - mu - lx(1), hill1, 1.0e-4_dp)
  call check_rel('L2 distance from Jupiter against the Hill series', lx(2) - 1 + mu, hill2, 1.0e-4_dp)
  call check_abs('L3 against -1 - 5 mu / 12', lx(3), -1 - 5*mu/12, 1.0e-5_dp)
  call check_below('tadpole, Jacobi constant change (RK4)', drift_rk4(1), 1.0e-10_dp)
  call check_below('horseshoe, Jacobi constant change (RK4)', drift_rk4(2), 1.0e-10_dp)
  call check_below('tadpole, Jacobi constant change (Dormand-Prince)', drift_dp(1), 1.0e-10_dp)
  call check_below('horseshoe, Jacobi constant change (Dormand-Prince)', drift_dp(2), 1.0e-10_dp)
  call check_true('tadpole stays on the L4 side (0 < phi < 180 deg)', &
                  phmin(1) > 0 .and. phmax(1) < 180)
  call check_true('horseshoe goes round L3 and turns back before Jupiter on both sides', &
                  phmin(2) > 5 .and. phmin(2) < 60 .and. phmax(2) > 300 .and. phmax(2) < 355)
  call check_abs('Routh critical mass ratio', mu_routh, mu_routh_exact, 1.0e-12_dp)
  call check_below('mu = 0.037: largest growth of a 1e-8 push over t = 1000', amp_max_stable, 100.0_dp)
  call check_below('mu = 0.037: no secular growth (late peak / early peak)', amp_halves(2)/amp_halves(1), 1.1_dp)
  call check_rel('mu = 0.040: growth rate against Re(lambda)', rate_fit(2), rate_theory(2), 0.02_dp)
  call check_summary('restricted_three_body')

contains

  !> Follow one orbit started on a circle of radius r0 at angle phi0 (from the
  !> Jupiter direction) with the circular speed r0^(-1/2) seen from the rotating
  !> frame, once with RK4 (saved) and once with Dormand-Prince (Jacobi check).
  subroutine orbit(k, name, phi0, r0, tend)
    integer, intent(in) :: k
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: phi0, r0, tend
    real(dp) :: u(4), w(4), u0(4), t, tw, hw, c0, vt, phi
    integer :: i, n, uo

    vt = 1/sqrt(r0) - r0           ! inertial circular speed minus frame speed
    u0 = [r0*cos(phi0), r0*sin(phi0), -vt*sin(phi0), vt*cos(phi0)]
    u = u0
    w = u0
    c0 = jacobi(u0)
    drift_rk4(k) = 0
    drift_dp(k) = 0
    phmin(k) = 360
    phmax(k) = 0
    n = nint(tend/h)
    t = 0
    tw = 0
    hw = 1.0e-2_dp
    call csv_open(uo, name, 't,x,y,vx,vy,C')
    call csv_row(uo, [t, u, c0])
    do i = 1, n
      call rk4_step(rhs, t, u, h)
      t = i*h
      phi = modulo(atan2(u(2), u(1))*180/pi, 360.0_dp)
      phmin(k) = min(phmin(k), phi)
      phmax(k) = max(phmax(k), phi)
      if (mod(i, 100) == 0) then
        drift_rk4(k) = max(drift_rk4(k), abs(jacobi(u) - c0))
        call csv_row(uo, [t, u, jacobi(u)])
        call dopri5(rhs, tw, w, t, 1.0e-12_dp, 1.0e-12_dp, hw)
        drift_dp(k) = max(drift_dp(k), abs(jacobi(w) - c0))
      end if
    end do
    call csv_close(uo)
  end subroutine orbit

  !> A displacement of 1e-8 from L4 (zero velocity) for mu = 0.037 and 0.040.
  !> The size of the displacement is written out every 0.1 time units; for
  !> mu = 0.040 the growth rate is fitted to the log of its envelope.
  subroutine growth(amp_stable, halves, rfit, rth)
    real(dp), intent(out) :: amp_stable, halves(2), rfit(2), rth(2)
    real(dp), parameter :: d0 = 1.0e-8_dp, dt = 0.1_dp, tend = 1000.0_dp, win = 10.0_dp
    real(dp), parameter :: mus(2) = [0.037_dp, 0.040_dp]
    integer, parameter :: n = nint(tend/dt), nper = nint(win/dt)
    real(dp) :: u(4), t, hh, x4, y4, tc(n/nper), env(n/nper)
    real(dp), allocatable :: d(:, :)
    integer :: j, i, nw, uo

    allocate (d(0:n, 2))

    do j = 1, 2
      mu = mus(j)
      call find_l4(x4, y4)
      rth(j) = l4_growth_rate()
      u = [x4 + d0, y4, 0.0_dp, 0.0_dp]
      t = 0
      hh = 1.0e-2_dp
      d(0, j) = d0
      do i = 1, n
        call dopri5(rhs, t, u, i*dt, 1.0e-13_dp, 1.0e-15_dp, hh)
        d(i, j) = sqrt((u(1) - x4)**2 + (u(2) - y4)**2)
      end do
      ! envelope: the largest displacement in each window of 10 time units
      nw = 0
      do i = 1, n/nper
        nw = nw + 1
        tc(nw) = (i - 0.5_dp)*win
        env(nw) = maxval(d((i - 1)*nper + 1:i*nper, j))
      end do
      ! fit where the push is grown enough to dominate but still tiny (t in 30..180)
      rfit(j) = fit_slope(tc(4:18), log(env(4:18)))
    end do
    amp_stable = maxval(d(:, 1))/d0
    halves(1) = maxval(d(0:n/2, 1))/d0
    halves(2) = maxval(d(n/2:n, 1))/d0

    call csv_open(uo, 'restricted_three_body_growth.csv', 't,d_mu0037,d_mu0040')
    do i = 0, n
      if (d(i, 2) > 0.1_dp) exit
      call csv_row(uo, [i*dt, d(i, 1), d(i, 2)])
    end do
    call csv_close(uo)
  end subroutine growth

end program restricted_three_body
