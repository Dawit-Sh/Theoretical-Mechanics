!> Kapitza's pendulum and the Mathieu stability chart.
!> 1. A pendulum whose pivot shakes up and down as a cos(w t). Linearised about the
!>    upright position it is a Mathieu equation; the upright position is stable when
!>    both Floquet multipliers of the one-period monodromy matrix lie on the unit
!>    circle, |trace| < 2. The threshold w_c is found by bisection and compared with
!>    the Mathieu characteristic value a0(q) and with Kapitza's a^2 w^2 > 2 g l.
!> 2. The chart of x'' + w0^2 (1 + h cos(W t)) x = 0 over (W / w0, h), with the
!>    resonance tongues at W = 2 w0 / n, and the edges of the first three tongues
!>    against the series for the Mathieu characteristic values.
module kapitza_mathieu_model
  use mech_kinds, only: dp, twopi
  use mech_integrators, only: rk4_step
  implicit none

  real(dp), parameter :: g = 9.81_dp, l = 1.0_dp
  real(dp) :: amp = 0.05_dp          ! pivot amplitude a (module variable, changed in sweeps)
  real(dp) :: wd = 100.0_dp          ! drive frequency w of the pivot
  real(dp) :: hm = 0.1_dp            ! Mathieu modulation depth h
  real(dp) :: wm = 2.0_dp            ! Mathieu drive frequency W (w0 = 1)
  integer, parameter :: nfloq = 2000 ! RK4 steps per drive period for the monodromy matrix

contains

  !> Upright pendulum, angle phi from the upward vertical, nonlinear.
  subroutine rhs_pend(t, y, dydt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: dydt(:)
    dydt(1) = y(2)
    dydt(2) = (g - amp*wd**2*cos(wd*t))*sin(y(1))/l
  end subroutine rhs_pend

  !> The linearised upright pendulum, two solutions side by side (the monodromy columns).
  subroutine rhs_lin(t, y, dydt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: dydt(:)
    real(dp) :: k
    k = (g - amp*wd**2*cos(wd*t))/l
    dydt(1) = y(2)
    dydt(2) = k*y(1)
    dydt(3) = y(4)
    dydt(4) = k*y(3)
  end subroutine rhs_lin

  !> Mathieu oscillator x'' = -(1 + h cos(W t)) x, two solutions side by side.
  subroutine rhs_mathieu(t, y, dydt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: dydt(:)
    real(dp) :: k
    k = -(1 + hm*cos(wm*t))
    dydt(1) = y(2)
    dydt(2) = k*y(1)
    dydt(3) = y(4)
    dydt(4) = k*y(3)
  end subroutine rhs_mathieu

  !> Trace of the monodromy matrix of the upright pendulum over one drive period.
  function trace_pend(n) result(tr)
    integer, intent(in) :: n
    real(dp) :: tr, y(4), h, t
    integer :: i
    y = [1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
    h = (twopi/wd)/n
    t = 0
    do i = 1, n
      call rk4_step(rhs_lin, t, y, h)
      t = i*h
    end do
    tr = y(1) + y(4)
  end function trace_pend

  !> Trace of the Mathieu monodromy matrix over one period 2 pi / W.
  function trace_mathieu(n) result(tr)
    integer, intent(in) :: n
    real(dp) :: tr, y(4), h, t
    integer :: i
    y = [1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
    h = (twopi/wm)/n
    t = 0
    do i = 1, n
      call rk4_step(rhs_mathieu, t, y, h)
      t = i*h
    end do
    tr = y(1) + y(4)
  end function trace_mathieu

  !> |trace| - 2 of the upright pendulum as a function of the drive frequency w.
  function margin_pend(w) result(f)
    real(dp), intent(in) :: w
    real(dp) :: f
    wd = w
    f = abs(trace_pend(nfloq)) - 2
  end function margin_pend

  !> |trace| - 2 of the Mathieu oscillator as a function of W (h fixed in hm).
  function margin_mathieu(w) result(f)
    real(dp), intent(in) :: w
    real(dp) :: f
    wm = w
    f = abs(trace_mathieu(nfloq)) - 2
  end function margin_mathieu

  !> Mathieu characteristic value a0(q), series to q^8 (DLMF 28.6.1).
  pure function a0_series(q) result(a)
    real(dp), intent(in) :: q
    real(dp) :: a
    a = -q**2/2 + 7*q**4/128 - 29*q**6/2304 + 68687*q**8/18874368.0_dp
  end function a0_series

end module kapitza_mathieu_model

program kapitza_mathieu
  use mech_kinds, only: dp, twopi
  use mech_integrators, only: rk4_step
  use mech_special, only: bisect
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_above, check_summary
  use kapitza_mathieu_model
  implicit none

  real(dp) :: wc, wc_series, wk, q, tr, mu, slow_kap, slow_meas, y(2), t, h, phimax_s, phimax_u
  real(dp) :: tcross(400), yold(2), s, w_hi, w_lo
  real(dp) :: lo(3), hi(3), lo_s(3), hi_s(3), aa, qq
  real(dp), parameter :: ratios(8) = [0.02_dp, 0.03_dp, 0.05_dp, 0.075_dp, 0.1_dp, 0.15_dp, 0.2_dp, 0.3_dp]
  integer :: i, j, k, n, nc, ur, uw, ut, uc
  integer, parameter :: nw = 231, nh = 101

  call csv_open(ur, 'kapitza_mathieu_results.csv', 'name,value')

  ! ---- 1. Threshold of the upright position, a / l = 0.05 -------------------------
  amp = 0.05_dp
  q = 2*amp/l
  wk = sqrt(2*g*l)/amp
  wc_series = sqrt(-4*g/(l*a0_series(q)))
  ! bracket: unstable 10% below Kapitza's value, stable 10% above
  wc = bisect(margin_pend, 0.9_dp*wk, 1.1_dp*wk, 1.0e-11_dp)
  call result_put(ur, 'wc', wc)
  call result_put(ur, 'wc_series', wc_series)
  call result_put(ur, 'wc_kapitza', wk)
  call check_rel('threshold w_c against the Mathieu value sqrt(-4g/(l a0(q)))', wc, wc_series, 1.0e-9_dp)
  call check_rel('threshold w_c against Kapitza sqrt(2gl)/a (leading order)', wc, wk, 1.0e-3_dp)

  ! the threshold for several a / l
  call csv_open(uw, 'kapitza_mathieu_threshold.csv', 'a_over_l,wc,wc_series,wc_kapitza')
  do k = 1, size(ratios)
    amp = ratios(k)*l
    wk = sqrt(2*g*l)/amp
    w_lo = 0.8_dp*wk
    w_hi = 1.3_dp*wk
    call csv_row(uw, [ratios(k), bisect(margin_pend, w_lo, w_hi, 1.0e-10_dp), &
                      sqrt(-4*g/(l*a0_series(2*ratios(k)))), wk])
  end do
  call csv_close(uw)

  ! ---- 2. Slow oscillation about the top, w = 1.3 w_c ------------------------------
  amp = 0.05_dp
  wd = 1.3_dp*wc
  tr = trace_pend(nfloq)
  mu = acos(tr/2)/(twopi/wd)                     ! Floquet exponent = slow frequency
  slow_kap = sqrt(amp**2*wd**2/(2*l**2) - g/l)   ! Kapitza's effective potential
  call result_put(ur, 'slow_floquet', mu)
  call result_put(ur, 'slow_kapitza', slow_kap)
  ! a small swing (0.01 rad) with the full nonlinear equation, 30 s
  h = (twopi/wd)/200
  n = nint(30.0_dp/h)
  y = [0.01_dp, 0.0_dp]
  t = 0
  nc = 0
  do i = 1, n
    yold = y
    call rk4_step(rhs_pend, t, y, h)
    t = i*h
    if (yold(1) < 0 .and. y(1) >= 0 .and. nc < size(tcross)) then
      s = yold(1)/(yold(1) - y(1))
      nc = nc + 1
      tcross(nc) = t - h + s*h
    end if
  end do
  slow_meas = twopi*(nc - 1)/(tcross(nc) - tcross(1))
  call result_put(ur, 'slow_measured', slow_meas)
  call check_rel('slow frequency of a 0.01 rad swing against the Floquet exponent', slow_meas, mu, 1.0e-3_dp)
  call check_rel('Floquet slow frequency against Kapitza sqrt(a^2w^2/2l^2 - g/l)', mu, slow_kap, 5.0e-3_dp)

  ! ---- 3. Nonlinear runs from 0.2 rad: above the threshold it stays up, below it falls
  call csv_open(ut, 'kapitza_mathieu_runs.csv', 't,phi_above,phi_below')
  h = 2.0e-4_dp
  n = nint(8.0_dp/h)
  phimax_s = 0
  phimax_u = 0
  block
    real(dp) :: ya(2), yb(2), ta, tb
    ya = [0.2_dp, 0.0_dp]
    yb = [0.2_dp, 0.0_dp]
    ta = 0
    tb = 0
    call csv_row(ut, [0.0_dp, ya(1), yb(1)])
    do i = 1, n
      wd = 1.3_dp*wc
      call rk4_step(rhs_pend, ta, ya, h)
      ta = i*h
      wd = 0.8_dp*wc
      call rk4_step(rhs_pend, tb, yb, h)
      tb = i*h
      phimax_s = max(phimax_s, abs(ya(1)))
      phimax_u = max(phimax_u, abs(yb(1)))
      if (mod(i, 10) == 0) call csv_row(ut, [ta, ya(1), yb(1)])
    end do
  end block
  call csv_close(ut)
  call result_put(ur, 'phimax_above', phimax_s)
  call result_put(ur, 'phimax_below', phimax_u)
  call check_below('w = 1.3 w_c: largest |phi| over 8 s (started at 0.2)', phimax_s, 0.25_dp)
  call check_above('w = 0.8 w_c: largest |phi| over 8 s (it falls)', phimax_u, 3.0_dp)

  ! ---- 4. Mathieu chart and tongue edges --------------------------------------------
  call csv_open(uc, 'kapitza_mathieu_chart.csv', 'W,h,trace')
  do j = 0, nh - 1
    hm = j*0.01_dp
    do i = 0, nw - 1
      wm = 0.3_dp + i*0.01_dp
      call csv_row(uc, [wm, hm, trace_mathieu(400)])
    end do
  end do
  call csv_close(uc)

  ! edges of tongue n at h = 0.1 against the characteristic-value series:
  ! with z = W t / 2 the equation is x'' + (a - 2 q cos 2z) x = 0, a = 4/W^2, |q| = a h / 2
  hm = 0.1_dp
  do k = 1, 3
    lo(k) = bisect(margin_mathieu, 2.0_dp/k - 0.12_dp/k, 2.0_dp/k - 1.0e-9_dp, 1.0e-13_dp)
    hi(k) = bisect(margin_mathieu, 2.0_dp/k + 1.0e-9_dp, 2.0_dp/k + 0.12_dp/k, 1.0e-13_dp)
    if (k == 3) then
      ! tongue 3 sits just below W = 2/3 at this h: bracket around its centre instead
      lo(k) = bisect(margin_mathieu, 0.64_dp, 0.6662_dp, 1.0e-13_dp)
      hi(k) = bisect(margin_mathieu, 0.6662_dp, 0.69_dp, 1.0e-13_dp)
    end if
    ! series edges, fixed point in a because q depends on a
    aa = real(k, dp)**2
    do i = 1, 100
      qq = aa*hm/2
      aa = edge_a(k, qq, .true.)
    end do
    lo_s(k) = 2/sqrt(aa)
    aa = real(k, dp)**2
    do i = 1, 100
      qq = aa*hm/2
      aa = edge_a(k, qq, .false.)
    end do
    hi_s(k) = 2/sqrt(aa)
  end do
  do k = 1, 3
    block
      character(len=1) :: c
      write (c, '(i1)') k
      call result_put(ur, 'tongue'//c//'_lo', lo(k))
      call result_put(ur, 'tongue'//c//'_hi', hi(k))
      call result_put(ur, 'tongue'//c//'_lo_series', lo_s(k))
      call result_put(ur, 'tongue'//c//'_hi_series', hi_s(k))
    end block
  end do
  call check_rel('tongue 1 (W near 2), lower edge at h = 0.1 against the series', lo(1), lo_s(1), 1.0e-10_dp)
  call check_rel('tongue 1 (W near 2), upper edge at h = 0.1 against the series', hi(1), hi_s(1), 1.0e-10_dp)
  call check_rel('tongue 2 (W near 1), lower edge at h = 0.1 against the series', lo(2), lo_s(2), 1.0e-6_dp)
  call check_rel('tongue 2 (W near 1), upper edge at h = 0.1 against the series', hi(2), hi_s(2), 1.0e-6_dp)
  call check_rel('tongue 3 (W near 2/3), lower edge at h = 0.1 against the series', lo(3), lo_s(3), 1.0e-5_dp)
  call check_rel('tongue 3 (W near 2/3), upper edge at h = 0.1 against the series', hi(3), hi_s(3), 1.0e-5_dp)
  call check_rel('tongue 1 width against Landau and Lifshitz first order, h w0', hi(1) - lo(1), hm, 1.0e-3_dp)

  call csv_close(ur)
  call check_summary('kapitza_mathieu')

contains

  !> The larger-a edge (upper = .true. gives the a-value of the lower W edge) of tongue n,
  !> Mathieu characteristic values a_n(q), b_n(q) for q > 0 (DLMF 28.6).
  pure function edge_a(nn, q, upper) result(a)
    integer, intent(in) :: nn
    real(dp), intent(in) :: q
    logical, intent(in) :: upper
    real(dp) :: a
    select case (nn)
    case (1)
      if (upper) then
        a = 1 + q - q**2/8 - q**3/64 - q**4/1536 + 11*q**5/36864
      else
        a = 1 - q - q**2/8 + q**3/64 - q**4/1536 - 11*q**5/36864
      end if
    case (2)
      if (upper) then
        a = 4 + 5*q**2/12 - 763*q**4/13824
      else
        a = 4 - q**2/12 + 5*q**4/13824
      end if
    case default
      if (upper) then
        a = 9 + q**2/16 + q**3/64 + 13*q**4/20480
      else
        a = 9 + q**2/16 - q**3/64 + 13*q**4/20480
      end if
    end select
  end function edge_a

end program kapitza_mathieu
