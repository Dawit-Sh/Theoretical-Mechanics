!> Heavy symmetric top (Lagrange's top). The full Euler-angle equations of motion
!> are integrated with the shared RK4, and the motion is checked against the exact
!> theory: the turning points of theta are roots of the cubic f(u), u = cos(theta),
!> the nutation period is 4 K(m) / sqrt(beta (u3 - u1)), and the mean precession
!> rate is a quadrature over one nutation period.
module heavy_top_model
  use mech_kinds, only: dp, pi
  use mech_special, only: bisect, simpson
  implicit none

  ! Units: I1 = 1 and M g l = 1 set the scale.
  real(dp), parameter :: i1 = 1.0_dp, i3 = 0.4_dp, mgl = 1.0_dp

  ! Cubic f(u) = (1 - u^2)(alpha - beta u) - (b - a u)^2 of the current run, and its roots.
  real(dp) :: ca, cb, calpha, cbeta
  real(dp) :: r1, r2, r3

contains

  !> State y = (theta, phi, psi, theta', phi', psi').
  subroutine rhs(t, y, dydt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: dydt(:)
    real(dp) :: s, c, w3, thdd, phdd, psdd
    s = sin(y(1))
    c = cos(y(1))
    w3 = y(6) + y(5)*c
    thdd = y(5)**2*s*c - (i3/i1)*w3*y(5)*s + (mgl/i1)*s
    phdd = y(4)*((i3/i1)*w3 - 2*y(5)*c)/s
    psdd = -phdd*c + y(5)*y(4)*s
    dydt(1) = y(4)
    dydt(2) = y(5)
    dydt(3) = y(6)
    dydt(4) = thdd
    dydt(5) = phdd
    dydt(6) = psdd
  end subroutine rhs

  !> Energy and the two conserved momenta p_phi, p_psi.
  pure subroutine invariants(y, e, pphi, ppsi)
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: e, pphi, ppsi
    real(dp) :: s, c, w3
    s = sin(y(1))
    c = cos(y(1))
    w3 = y(6) + y(5)*c
    e = i1*(y(4)**2 + (y(5)*s)**2)/2 + i3*w3**2/2 + mgl*c
    pphi = i1*y(5)*s**2 + i3*w3*c
    ppsi = i3*w3
  end subroutine invariants

  !> Set a, b, alpha, beta of the cubic from the state.
  subroutine set_cubic(y)
    real(dp), intent(in) :: y(:)
    real(dp) :: e, pphi, ppsi
    call invariants(y, e, pphi, ppsi)
    ca = ppsi/i1
    cb = pphi/i1
    calpha = 2*(e - ppsi**2/(2*i3))/i1
    cbeta = 2*mgl/i1
  end subroutine set_cubic

  function fcubic(u) result(f)
    real(dp), intent(in) :: u
    real(dp) :: f
    f = (1 - u**2)*(calpha - cbeta*u) - (cb - ca*u)**2
  end function fcubic

  !> The three real roots r1 <= r2 (in [-1, 1]) and r3 > 1, bracketed by the
  !> stationary points of the cubic and found by bisection.
  subroutine cubic_roots()
    real(dp) :: c3, c2, c1, disc, d1, d2
    c3 = cbeta
    c2 = -calpha - ca**2
    c1 = 2*ca*cb - cbeta
    disc = sqrt(c2**2 - 3*c3*c1)
    d1 = (-c2 - disc)/(3*c3)
    d2 = (-c2 + disc)/(3*c3)
    r1 = bisect(fcubic, max(-1.0_dp, d1 - 4), d1, 1.0e-16_dp)
    r2 = bisect(fcubic, d1, d2, 1.0e-16_dp)
    r3 = bisect(fcubic, max(1.0_dp, d2), 1.0e6_dp, 1.0e-14_dp)
  end subroutine cubic_roots

  !> Integrand of the precession over a quarter of the substitution
  !> u = r1 + (r2 - r1) sin^2 s, which turns du / sqrt(f) into 2 ds / sqrt(beta (r3 - u)).
  function prec_integrand(s) result(g)
    real(dp), intent(in) :: s
    real(dp) :: g, u
    u = r1 + (r2 - r1)*sin(s)**2
    g = (cb - ca*u)/(1 - u**2)/sqrt(cbeta*(r3 - u))
  end function prec_integrand

  pure function hermite(s, ya, da, yb, db, h) result(y)
    real(dp), intent(in) :: s, ya, da, yb, db, h
    real(dp) :: y
    y = (2*s**3 - 3*s**2 + 1)*ya + (s**3 - 2*s**2 + s)*h*da &
        + (-2*s**3 + 3*s**2)*yb + (s**3 - s**2)*h*db
  end function hermite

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

end module heavy_top_model

program heavy_top
  use mech_kinds, only: dp, pi
  use mech_integrators, only: rk4_step
  use mech_special, only: ellipk, simpson
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_abs, check_below, check_true, check_summary
  use heavy_top_model
  implicit none

  real(dp), parameter :: h = 2.0e-4_dp
  real(dp), parameter :: theta0 = pi/3
  integer :: ur, k
  real(dp) :: tn_ex, tn_num, om_ex, om_num, umin, umax, drift
  real(dp) :: w3s(4) = [10.0_dp, 20.0_dp, 40.0_dp, 80.0_dp], ratio(4)
  character(len=8) :: kinds(3) = [character(len=8) :: 'wavy', 'cusped', 'looping']
  real(dp) :: phd0s(3) = [0.25_dp, 0.0_dp, -0.7_dp]
  ! the looping top spins faster so its axis stays above the horizontal (theta < 85 degrees)
  real(dp) :: spins(3) = [6.0_dp, 6.0_dp, 10.0_dp]
  integer :: predicted, observed
  character(len=40) :: tag

  call csv_open(ur, 'heavy_top_results.csv', 'name,value')

  ! The three kinds of nutation, all from theta0 = 60 degrees with theta' = 0.
  do k = 1, 3
    call one_run(trim(kinds(k)), spins(k), phd0s(k), 10, .true., &
                 tn_ex, tn_num, om_ex, om_num, umin, umax, drift, predicted, observed)
    tag = trim(kinds(k))
    call result_put(ur, trim(tag)//'_u1', r1)
    call result_put(ur, trim(tag)//'_u2', r2)
    call result_put(ur, trim(tag)//'_u3', r3)
    call result_put(ur, trim(tag)//'_umin', umin)
    call result_put(ur, trim(tag)//'_umax', umax)
    call result_put(ur, trim(tag)//'_period_exact', tn_ex)
    call result_put(ur, trim(tag)//'_period', tn_num)
    call result_put(ur, trim(tag)//'_prec_exact', om_ex)
    call result_put(ur, trim(tag)//'_prec', om_num)
    call result_put(ur, trim(tag)//'_drift', drift)
    call result_put(ur, trim(tag)//'_type', real(observed, dp))
    call check_abs(trim(tag)//': lowest cos(theta) against root u1', umin, r1, 1.0e-10_dp)
    call check_abs(trim(tag)//': highest cos(theta) against root u2', umax, r2, 1.0e-10_dp)
    call check_rel(trim(tag)//': nutation period against 4K(m)/sqrt(beta(u3-u1))', tn_num, tn_ex, 1.0e-10_dp)
    call check_rel(trim(tag)//': mean precession rate against the quadrature', om_num, om_ex, 1.0e-10_dp)
    call check_below(trim(tag)//': largest relative change in E, p_phi, p_psi', drift, 1.0e-10_dp)
    call check_true(trim(tag)//': kind of nutation predicted from the roots is the one seen', &
                    predicted == observed .and. observed == k)
  end do

  ! Fast tops: cusped start, mean precession against M g l / (I3 w3).
  do k = 1, 4
    write (tag, '(a, i0)') 'fast', nint(w3s(k))
    call one_run(trim(tag), w3s(k), 0.0_dp, 10, k == 1, &
                 tn_ex, tn_num, om_ex, om_num, umin, umax, drift, predicted, observed)
    ratio(k) = om_num/(mgl/(i3*w3s(k)))
    call result_put(ur, trim(tag)//'_prec', om_num)
    call result_put(ur, trim(tag)//'_prec_exact', om_ex)
    call result_put(ur, trim(tag)//'_ratio', ratio(k))
    call check_rel(trim(tag)//': mean precession rate against the quadrature', om_num, om_ex, 1.0e-10_dp)
  end do
  call result_put(ur, 'fast_order', log((ratio(3) - 1)/(ratio(4) - 1))/log(2.0_dp))
  call check_rel('fast top, w3 = 80: precession against Mgl/(I3 w3)', ratio(4), 1.0_dp, 1.0e-3_dp)
  call check_rel('fast top: error of Mgl/(I3 w3) falls as 1/w3^2 (order 2)', &
                 log((ratio(3) - 1)/(ratio(4) - 1))/log(2.0_dp), 2.0_dp, 0.05_dp)
  call csv_close(ur)
  call check_summary('heavy_top')

contains

  !> One run of nper nutation periods from (theta0, phi' = phd0, psi' = w3 - phd0 cos theta0).
  !> Kind of nutation: 1 wavy (phi' keeps its sign), 2 cusped (phi' = 0 at a turning
  !> point), 3 looping (phi' changes sign).
  subroutine one_run(name, w3, phd0, nper, save_traj, tn_ex, tn_num, om_ex, om_num, &
                     umin, umax, drift, predicted, observed)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: w3, phd0
    integer, intent(in) :: nper
    logical, intent(in) :: save_traj
    real(dp), intent(out) :: tn_ex, tn_num, om_ex, om_num, umin, umax, drift
    integer, intent(out) :: predicted, observed

    real(dp) :: y(6), yold(6), da(6), db(6), t, e0, p0, q0, e, pp, pq, m, s, th, phi_t, phd_t
    real(dp) :: tmax_first, tmax_last, phi_first, phi_last, phd_top, phd_bottom, dphi
    integer :: i, nsteps, nmax, ut

    y = [theta0, 0.0_dp, 0.0_dp, 0.0_dp, phd0, w3 - phd0*cos(theta0)]
    call set_cubic(y)
    call cubic_roots()
    m = (r2 - r1)/(r3 - r1)
    tn_ex = 4*ellipk(m)/sqrt(cbeta*(r3 - r1))
    dphi = 4*simpson(prec_integrand, 0.0_dp, pi/2, 4000)
    om_ex = dphi/tn_ex

    ! Predicted kind from the sign of phi' = (b - a u)/(1 - u^2) at the two roots.
    if (abs(cb - ca*r1) < 1.0e-9_dp .or. abs(cb - ca*r2) < 1.0e-9_dp) then
      predicted = 2
    else if ((cb - ca*r1)*(cb - ca*r2) > 0) then
      predicted = 1
    else
      predicted = 3
    end if

    call invariants(y, e0, p0, q0)
    drift = 0
    umin = cos(theta0)
    umax = cos(theta0)
    phd_top = phd0
    phd_bottom = huge(1.0_dp)
    nmax = 0
    tmax_first = 0
    tmax_last = 0
    phi_first = 0
    phi_last = 0
    nsteps = nint(nper*tn_ex/h) + nint(0.25_dp*tn_ex/h)
    if (save_traj) call csv_open(ut, 'heavy_top_'//name//'.csv', 't,theta,phi,psi,thetadot,phidot,psidot')
    t = 0
    if (save_traj) call csv_row(ut, [t, y])
    do i = 1, nsteps
      yold = y
      call rk4_step(rhs, t, y, h)
      t = i*h
      call invariants(y, e, pp, pq)
      drift = max(drift, abs(e - e0)/abs(e0), abs(pp - p0)/abs(p0), abs(pq - q0)/abs(q0))
      if (save_traj .and. mod(i, 20) == 0) call csv_row(ut, [t, y])
      if (yold(4)*y(4) < 0) then
        ! theta' changes sign inside this step: a turning point of theta
        call rhs(t - h, yold, da)
        call rhs(t, y, db)
        s = hermite_root(yold(4), da(4), y(4), db(4), h)
        th = hermite(s, yold(1), da(1), y(1), db(1), h)
        phi_t = hermite(s, yold(2), da(2), y(2), db(2), h)
        phd_t = hermite(s, yold(5), da(5), y(5), db(5), h)
        umin = min(umin, cos(th))
        umax = max(umax, cos(th))
        if (yold(4) > 0) then
          ! theta reaches its largest value: u = u1
          nmax = nmax + 1
          if (nmax == 1) then
            tmax_first = t - h + s*h
            phi_first = phi_t
          end if
          tmax_last = t - h + s*h
          phi_last = phi_t
          phd_bottom = phd_t
        else
          phd_top = phd_t
        end if
      end if
    end do
    if (save_traj) call csv_close(ut)
    tn_num = (tmax_last - tmax_first)/(nmax - 1)
    om_num = (phi_last - phi_first)/(tmax_last - tmax_first)

    ! Observed kind from phi' at the two turning points.
    if (abs(phd_top) < 1.0e-6_dp .or. abs(phd_bottom) < 1.0e-6_dp) then
      observed = 2
    else if (phd_top*phd_bottom > 0) then
      observed = 1
    else
      observed = 3
    end if
    write (*, '(a, a, f8.3, a, f12.8, a, f12.8, a, i0, a, i0)') name, ': w3 =', w3, &
      '  u1 =', r1, '  u2 =', r2, '  turns =', nmax, '  kind =', observed
  end subroutine one_run

end program heavy_top
