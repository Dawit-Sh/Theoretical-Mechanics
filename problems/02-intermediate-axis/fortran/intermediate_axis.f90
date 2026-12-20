!> The intermediate axis flip (Dzhanibekov effect, tennis racket theorem).
!> A free rigid body with I1 < I2 < I3 is spun almost exactly about axis 2.
!> Euler's equations and the attitude matrix are integrated with the shared RK4;
!> omega(t) is checked against the exact solution in Jacobi elliptic functions
!> (Landau and Lifshitz, Mechanics, section 37) and the flip period against 4 K(m)
!> divided by the rate of the elliptic argument.
module intermediate_axis_model
  use mech_kinds, only: dp
  use mech_special, only: ellipk, jacobi_sncndn
  implicit none

  real(dp), parameter :: i1 = 1.0_dp, i2 = 2.0_dp, i3 = 3.0_dp

  ! Exact solution of the current run (case M^2 > 2 E I2)
  real(dp) :: amp1, amp2, amp3, rate, mpar, kk

contains

  !> y(1:3) = omega in the body frame, y(4:12) = the columns of the attitude matrix R
  !> (body axes seen in the lab). dR/dt = R [omega]x.
  subroutine rhs(t, y, dydt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: y(:)
    real(dp), intent(out) :: dydt(:)
    dydt(1) = (i2 - i3)/i1*y(2)*y(3)
    dydt(2) = (i3 - i1)/i2*y(3)*y(1)
    dydt(3) = (i1 - i2)/i3*y(1)*y(2)
    dydt(4:6) = y(3)*y(7:9) - y(2)*y(10:12)
    dydt(7:9) = -y(3)*y(4:6) + y(1)*y(10:12)
    dydt(10:12) = y(2)*y(4:6) - y(1)*y(7:9)
  end subroutine rhs

  pure function energy(w) result(e)
    real(dp), intent(in) :: w(:)
    real(dp) :: e
    e = (i1*w(1)**2 + i2*w(2)**2 + i3*w(3)**2)/2
  end function energy

  pure function msq(w) result(m2)
    real(dp), intent(in) :: w(:)
    real(dp) :: m2
    m2 = (i1*w(1))**2 + (i2*w(2))**2 + (i3*w(3))**2
  end function msq

  !> Angular momentum in the lab frame, L = R (I omega).
  pure function l_lab(y) result(l)
    real(dp), intent(in) :: y(:)
    real(dp) :: l(3)
    l = i1*y(1)*y(4:6) + i2*y(2)*y(7:9) + i3*y(3)*y(10:12)
  end function l_lab

  !> Largest entry of R^T R - 1.
  pure function orth_err(y) result(err)
    real(dp), intent(in) :: y(:)
    real(dp) :: err, r(3, 3)
    integer :: a, b
    r = reshape(y(4:12), [3, 3])
    err = 0
    do a = 1, 3
      do b = 1, 3
        err = max(err, abs(dot_product(r(:, a), r(:, b)) - merge(1.0_dp, 0.0_dp, a == b)))
      end do
    end do
  end function orth_err

  !> Set the exact solution for a start at omega = (0, w2, w3), which is the moment
  !> sn = 1, cn = 0, dn = k' of the Landau-Lifshitz solution (argument tau = K).
  subroutine set_exact(w)
    real(dp), intent(in) :: w(3)
    real(dp) :: e, m2
    e = energy(w)
    m2 = msq(w)
    amp1 = sqrt((2*e*i3 - m2)/(i1*(i3 - i1)))
    amp2 = sqrt((2*e*i3 - m2)/(i2*(i3 - i2)))
    amp3 = sqrt((m2 - 2*e*i1)/(i3*(i3 - i1)))
    rate = sqrt((i3 - i2)*(m2 - 2*e*i1)/(i1*i2*i3))
    mpar = (i2 - i1)*(2*e*i3 - m2)/((i3 - i2)*(m2 - 2*e*i1))
    kk = ellipk(mpar)
  end subroutine set_exact

  function omega_exact(t) result(w)
    real(dp), intent(in) :: t
    real(dp) :: w(3), sn, cn, dn
    call jacobi_sncndn(rate*t + kk, mpar, sn, cn, dn)
    w = [amp1*cn, amp2*sn, amp3*dn]
  end function omega_exact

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

end module intermediate_axis_model

program intermediate_axis
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_summary
  use intermediate_axis_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp
  real(dp), parameter :: sweep(7) = [0.2_dp, 0.1_dp, 0.05_dp, 0.02_dp, 0.01_dp, 0.005_dp, 0.001_dp]
  real(dp) :: y(12), yold(12), da(12), db(12), t, e0, m0, l0(3), w(3)
  real(dp) :: err_w, de, dm, dl, dorth, period_exact, s, tc(10), period, tflip
  integer :: i, n, nc, ut, ur, us, k

  call csv_open(ur, 'intermediate_axis_results.csv', 'name,value')

  ! Main run: spun about axis 2 with a small 0.05 about axis 3, three flip periods.
  w = [0.0_dp, 1.0_dp, 0.05_dp]
  call set_exact(w)
  period_exact = 4*kk/rate
  y = 0
  y(1:3) = w
  y(4) = 1
  y(8) = 1
  y(12) = 1
  e0 = energy(y(1:3))
  m0 = msq(y(1:3))
  l0 = l_lab(y)
  err_w = 0
  de = 0
  dm = 0
  dl = 0
  dorth = 0
  nc = 0
  n = nint(3*period_exact/h)
  t = 0
  call csv_open(ut, 'intermediate_axis_rk4.csv', 't,w1,w2,w3,R11,R21,R31,R12,R22,R32,R13,R23,R33')
  call csv_row(ut, [t, y])
  do i = 1, n
    yold = y
    call rk4_step(rhs, t, y, h)
    t = i*h
    err_w = max(err_w, maxval(abs(y(1:3) - omega_exact(t))))
    de = max(de, abs(energy(y(1:3)) - e0)/e0)
    dm = max(dm, abs(msq(y(1:3)) - m0)/m0)
    dl = max(dl, maxval(abs(l_lab(y) - l0)))
    dorth = max(dorth, orth_err(y))
    if (yold(2) > 0 .and. y(2) <= 0 .and. nc < size(tc)) then
      call rhs(t - h, yold, da)
      call rhs(t, y, db)
      s = hermite_root(yold(2), da(2), y(2), db(2), h)
      nc = nc + 1
      tc(nc) = t - h + s*h
    end if
    if (mod(i, 50) == 0) call csv_row(ut, [t, y])
  end do
  call csv_close(ut)
  period = (tc(nc) - tc(1))/(nc - 1)
  tflip = 2*tc(1)   ! omega2 first crosses zero a quarter period in, halfway through the flip

  call result_put(ur, 'm', mpar)
  call result_put(ur, 'K', kk)
  call result_put(ur, 'rate', rate)
  call result_put(ur, 'period_exact', period_exact)
  call result_put(ur, 'period', period)
  call result_put(ur, 'flip_time', tflip)
  call result_put(ur, 'err_omega', err_w)
  call result_put(ur, 'drift_energy', de)
  call result_put(ur, 'drift_msq', dm)
  call result_put(ur, 'drift_l_lab', dl)
  call result_put(ur, 'orth_err', dorth)
  call check_below('omega(t) against the Jacobi elliptic solution, every step', err_w, 1.0e-10_dp)
  call check_rel('flip period against 4 K(m) / rate', period, period_exact, 1.0e-10_dp)
  call check_rel('time of one flip (axis 2 turned over) against 2 K(m) / rate', tflip, period_exact/2, 1.0e-10_dp)
  call check_below('largest relative change in the energy', de, 1.0e-11_dp)
  call check_below('largest relative change in |L|^2', dm, 1.0e-11_dp)
  call check_below('L in the lab frame, largest change', dl, 1.0e-9_dp)
  call check_below('attitude matrix stays a rotation (R^T R - 1)', dorth, 1.0e-9_dp)

  ! Period against the size of the small spin about axis 3: it grows like log(1/w3).
  call csv_open(us, 'intermediate_axis_sweep.csv', 'w3,period_exact,period')
  do k = 1, size(sweep)
    w = [0.0_dp, 1.0_dp, sweep(k)]
    call set_exact(w)
    period_exact = 4*kk/rate
    y = 0
    y(1:3) = w
    y(4) = 1
    y(8) = 1
    y(12) = 1
    nc = 0
    n = nint(1.5_dp*period_exact/h)
    t = 0
    do i = 1, n
      yold = y
      call rk4_step(rhs, t, y, h)
      t = i*h
      if (yold(2) > 0 .and. y(2) <= 0 .and. nc < size(tc)) then
        call rhs(t - h, yold, da)
        call rhs(t, y, db)
        s = hermite_root(yold(2), da(2), y(2), db(2), h)
        nc = nc + 1
        tc(nc) = t - h + s*h
      end if
    end do
    period = tc(2) - tc(1)
    call csv_row(us, [sweep(k), period_exact, period])
    call check_rel('sweep: period against 4 K(m) / rate', period, period_exact, 1.0e-9_dp)
  end do
  call csv_close(us)
  call csv_close(ur)
  call check_summary('intermediate_axis')
end program intermediate_axis
