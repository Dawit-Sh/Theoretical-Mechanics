!> Brachistochrone and tautochrone.
!>
!> Part 1: the fastest path for a bead sliding from rest at (0, 0) to (X, -Y).
!>   The path is a polygon through N + 1 points with fixed x and free y. Each
!>   straight piece is crossed in 2 L / (v_a + v_b), with v = sqrt(2 g depth) from
!>   energy. The total time is minimised over the free heights by Newton's method
!>   (exact gradient and tridiagonal Hessian). Nothing about a cycloid goes in;
!>   the check is that the answer lands on one.
!> Part 2: the tautochrone. A bead on the cycloid x = R(phi + sin phi),
!>   y = R(1 - cos phi), released from rest at any phi0, has the same period
!>   4 pi sqrt(R / g).
module brachistochrone_model
  use mech_kinds, only: dp, pi
  implicit none
  real(dp), parameter :: g = 9.81_dp
  ! Part 1: end point, number of pieces, grid exponent
  real(dp), parameter :: xend = 2.0_dp, yend = 1.0_dp
  integer, parameter :: npieces = 400
  real(dp), parameter :: grid_power = 3.0_dp
  real(dp) :: xs(0:npieces)
  ! Part 2: the bowl
  real(dp), parameter :: rbowl = 1.0_dp
  ! used by the root finders
  real(dp) :: target_ratio, target_x, rcyc
contains

  !> Grid x_i = X (i/N)^p: points close together near the start, where the fastest
  !> path leaves vertically.
  subroutine make_grid()
    integer :: i
    do i = 0, npieces
      xs(i) = xend*(real(i, dp)/npieces)**grid_power
    end do
  end subroutine make_grid

  !> Total time along the polygon with heights y(0:N) (y(0) = 0, all others < 0).
  pure function total_time(y) result(t)
    real(dp), intent(in) :: y(0:npieces)
    real(dp) :: t, va, vb, l
    integer :: i
    t = 0
    va = 0
    do i = 0, npieces - 1
      vb = sqrt(-2*g*y(i + 1))
      l = sqrt((xs(i + 1) - xs(i))**2 + (y(i + 1) - y(i))**2)
      t = t + 2*l/(va + vb)
      va = vb
    end do
  end function total_time

  !> Gradient grad(1:N-1) and tridiagonal Hessian (diagonal hd, off-diagonal ho)
  !> of the total time with respect to the free heights y(1:N-1).
  pure subroutine derivatives(y, grad, hd, ho)
    real(dp), intent(in) :: y(0:npieces)
    real(dp), intent(out) :: grad(npieces - 1), hd(npieces - 1), ho(npieces - 2)
    real(dp) :: dx, d, l, la, lb, laa, va, vb, s, sa, sb, saa, sbb
    real(dp) :: fa, fb, faa, fbb, fab
    integer :: i
    grad = 0
    hd = 0
    ho = 0
    do i = 0, npieces - 1
      ! piece from point a = i to point b = i + 1
      dx = xs(i + 1) - xs(i)
      d = y(i + 1) - y(i)
      l = sqrt(dx**2 + d**2)
      la = -d/l
      lb = d/l
      laa = dx**2/l**3            ! = l_bb = -l_ab
      va = sqrt(-2*g*y(i))
      vb = sqrt(-2*g*y(i + 1))
      s = va + vb
      sb = -g/vb
      sbb = -g**2/vb**3
      ! f = 2 l / s
      fb = 2*(lb/s - l*sb/s**2)
      fbb = 2*(laa/s - 2*lb*sb/s**2 - l*sbb/s**2 + 2*l*sb**2/s**3)
      if (i + 1 <= npieces - 1) then
        grad(i + 1) = grad(i + 1) + fb
        hd(i + 1) = hd(i + 1) + fbb
      end if
      if (i >= 1) then
        sa = -g/va
        saa = -g**2/va**3
        fa = 2*(la/s - l*sa/s**2)
        faa = 2*(laa/s - 2*la*sa/s**2 - l*saa/s**2 + 2*l*sa**2/s**3)
        fab = 2*(-laa/s - la*sb/s**2 - lb*sa/s**2 + 2*l*sa*sb/s**3)
        grad(i) = grad(i) + fa
        hd(i) = hd(i) + faa
        if (i + 1 <= npieces - 1) ho(i) = ho(i) + fab
      end if
    end do
  end subroutine derivatives

  !> Solve the symmetric tridiagonal system (hd + shift, ho) x = b (Thomas algorithm).
  !> ok is false if a pivot is not positive (the matrix is not positive definite).
  pure subroutine solve_tridiagonal(hd, ho, shift, b, x, ok)
    real(dp), intent(in) :: hd(:), ho(:), shift, b(:)
    real(dp), intent(out) :: x(:)
    logical, intent(out) :: ok
    real(dp) :: c(size(b)), dd(size(b)), piv
    integer :: i, m
    m = size(b)
    ok = .true.
    piv = hd(1) + shift
    if (piv <= 0) then
      ok = .false.
      return
    end if
    c(1) = 0
    if (m > 1) c(1) = ho(1)/piv
    dd(1) = b(1)/piv
    do i = 2, m
      piv = hd(i) + shift - ho(i - 1)*c(i - 1)
      if (piv <= 0) then
        ok = .false.
        return
      end if
      if (i < m) c(i) = ho(i)/piv
      dd(i) = (b(i) - ho(i - 1)*dd(i - 1))/piv
    end do
    x(m) = dd(m)
    do i = m - 1, 1, -1
      x(i) = dd(i) - c(i)*x(i + 1)
    end do
  end subroutine solve_tridiagonal

  !> Newton's method with a positive-definite shift when needed and a backtracking
  !> line search that keeps every point below the start. Starts from the straight line.
  !> Stops when a full Newton step moves no point by more than 1e-13.
  subroutine fastest_path(y, iterations)
    real(dp), intent(out) :: y(0:npieces)
    integer, intent(out) :: iterations
    real(dp) :: grad(npieces - 1), hd(npieces - 1), ho(npieces - 2), step(npieces - 1)
    real(dp) :: ytry(0:npieces), t0, t1, shift, alpha
    logical :: ok
    integer :: it, k
    do k = 0, npieces
      y(k) = -yend*xs(k)/xend
    end do
    iterations = 0
    do it = 1, 200
      iterations = it
      call derivatives(y, grad, hd, ho)
      shift = 0
      do
        call solve_tridiagonal(hd, ho, shift, -grad, step, ok)
        if (ok) then
          if (dot_product(step, grad) < 0) exit
        end if
        shift = max(2*shift, 1.0e-6_dp*maxval(abs(hd)))
      end do
      t0 = total_time(y)
      alpha = 1
      do k = 1, 60
        ytry = y
        ytry(1:npieces - 1) = y(1:npieces - 1) + alpha*step
        if (all(ytry(1:npieces) < 0)) then
          t1 = total_time(ytry)
          ! Near the minimum the time changes by less than its rounding error, so
          ! allow a few units of rounding; otherwise the search stalls early.
          if (t1 <= t0*(1 + 1.0e-14_dp)) exit
        end if
        alpha = alpha/2
      end do
      y = ytry
      ! Converged only on a full Newton step that is tiny.
      if (alpha == 1 .and. maxval(abs(step)) < 1.0e-13_dp) exit
    end do
  end subroutine fastest_path

  !> (theta - sin theta) / (1 - cos theta) - X/Y, zero at the cycloid's end angle.
  function end_angle_eq(th) result(f)
    real(dp), intent(in) :: th
    real(dp) :: f
    f = (th - sin(th))/(1 - cos(th)) - target_ratio
  end function end_angle_eq

  !> R (theta - sin theta) - x, zero at the cycloid's angle for a given x.
  function x_angle_eq(th) result(f)
    real(dp), intent(in) :: th
    real(dp) :: f
    f = rcyc*(th - sin(th)) - target_x
  end function x_angle_eq

  !> Bead on the cycloid bowl: phi'' = tan(phi / 2) (phi'^2 / 2 - g / (2 R)).
  subroutine bowl_rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1) = u(2)
    dudt(2) = tan(u(1)/2)*(u(2)**2/2 - g/(2*rbowl))
  end subroutine bowl_rhs

  pure function hermite_root(ya, da, yb, db, hh) result(s)
    real(dp), intent(in) :: ya, da, yb, db, hh
    real(dp) :: s, a, b, fa, fs
    integer :: it
    a = 0
    b = 1
    fa = ya
    do it = 1, 60
      s = (a + b)/2
      fs = (2*s**3 - 3*s**2 + 1)*ya + (s**3 - 2*s**2 + s)*hh*da &
           + (-2*s**3 + 3*s**2)*yb + (s**3 - s**2)*hh*db
      if (sign(1.0_dp, fs) == sign(1.0_dp, fa)) then
        a = s
        fa = fs
      else
        b = s
      end if
    end do
    s = (a + b)/2
  end function hermite_root
end module brachistochrone_model

program brachistochrone
  use mech_kinds, only: dp, pi
  use mech_integrators, only: rk4_step
  use mech_special, only: bisect, ellipk
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_summary
  use brachistochrone_model
  implicit none

  integer, parameter :: namp = 7
  real(dp), parameter :: amps(namp) = [0.1_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 2.5_dp, 3.0_dp]
  real(dp), parameter :: hb = 1.0e-4_dp
  real(dp) :: y(0:npieces), th_end, t_path, t_exact, t_line, th, dev, devmax
  real(dp) :: u(2), uold(2), t, w, period_exact, tc(10), periods(namp), err_shape, err_max, circle
  integer :: i, k, iters, nc, ut, ur, nsteps
  character(len=80) :: label

  ! ---- Part 1: the fastest path --------------------------------------------
  call make_grid()
  call fastest_path(y, iters)
  t_path = total_time(y)

  ! The cycloid through the end point, for comparison only.
  target_ratio = xend/yend
  th_end = bisect(end_angle_eq, 1.0e-6_dp, 2*pi - 1.0e-6_dp, 1.0e-15_dp)
  rcyc = yend/(1 - cos(th_end))
  t_exact = th_end*sqrt(rcyc/g)
  t_line = sqrt(2*(xend**2 + yend**2)/(g*yend))

  devmax = 0
  call csv_open(ut, 'brachistochrone_path.csv', 'x,y,y_cycloid')
  do i = 0, npieces
    target_x = xs(i)
    if (i == 0) then
      th = 0
    else
      th = bisect(x_angle_eq, 0.0_dp, th_end + 1.0e-9_dp, 1.0e-15_dp)
    end if
    dev = abs(y(i) + rcyc*(1 - cos(th)))
    devmax = max(devmax, dev)
    call csv_row(ut, [xs(i), y(i), -rcyc*(1 - cos(th))])
  end do
  call csv_close(ut)

  ! ---- Part 2: the tautochrone ---------------------------------------------
  w = sqrt(g/(4*rbowl))
  period_exact = 4*pi*sqrt(rbowl/g)
  nsteps = nint(3.2_dp*period_exact/hb)
  err_max = 0
  call csv_open(ut, 'brachistochrone_bowl.csv', 'phi0,period,period_circle')
  do k = 1, namp
    u = [amps(k), 0.0_dp]
    t = 0
    nc = 0
    do i = 1, nsteps
      uold = u
      call rk4_step(bowl_rhs, t, u, hb)
      t = i*hb
      ! exact: sin(phi / 2) = sin(phi0 / 2) cos(w t), since the arc length 4 R sin(phi/2)
      ! moves in simple harmonic motion
      err_shape = abs(u(1) - 2*asin(sin(amps(k)/2)*cos(w*t)))
      err_max = max(err_max, err_shape)
      if (uold(1) > 0 .and. u(1) <= 0 .and. nc < size(tc)) then
        nc = nc + 1
        tc(nc) = (i - 1)*hb + hb*hermite_root(uold(1), uold(2), u(1), u(2), hb)
      end if
    end do
    periods(k) = (tc(nc) - tc(1))/(nc - 1)
    ! a circular bowl of radius 4R (same small swings), released from the same arc length
    circle = 4*ellipk(sin(sin(amps(k)/2)/2)**2)/w
    call csv_row(ut, [amps(k), periods(k), circle])
  end do
  call csv_close(ut)

  call csv_open(ur, 'brachistochrone_results.csv', 'name,value')
  call result_put(ur, 'newton_iterations', real(iters, dp))
  call result_put(ur, 'time_path', t_path)
  call result_put(ur, 'time_cycloid', t_exact)
  call result_put(ur, 'time_line', t_line)
  call result_put(ur, 'theta_end', th_end)
  call result_put(ur, 'radius', rcyc)
  call result_put(ur, 'max_deviation_over_r', devmax/rcyc)
  call result_put(ur, 'bowl_shape_error', err_max)
  do k = 1, namp
    write (label, '(a, f3.1)') 'period_', amps(k)
    call result_put(ur, trim(label), periods(k))
  end do
  call csv_close(ur)

  write (*, '(a, i0, a)') 'Newton converged in ', iters, ' iterations'
  call check_rel('time on the computed path against the cycloid, theta_end sqrt(R / g)', t_path, t_exact, 1.0e-5_dp)
  call check_below('largest distance of the path points from the cycloid, over R', devmax/rcyc, 1.0e-4_dp)
  do k = 1, namp
    write (label, '(a, f3.1, a)') 'bowl period from phi0 = ', amps(k), ' against 4 pi sqrt(R / g)'
    call check_rel(trim(label), periods(k), period_exact, 1.0e-8_dp)
  end do
  call check_below('bowl, largest error in phi(t) against the exact motion', err_max, 1.0e-8_dp)
  call check_summary('brachistochrone')
end program brachistochrone
