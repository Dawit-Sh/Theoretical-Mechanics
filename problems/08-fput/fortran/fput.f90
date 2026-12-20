!> Fermi-Pasta-Ulam-Tsingou alpha chain: 32 moving masses between two fixed walls,
!> springs with a quadratic correction to the force, all the energy in the lowest
!> normal mode at the start. Yoshida's 4th order symplectic integrator.
!>
!> Run 1 (alpha = 0.25): mode energies over time, the spreading and the recurrence.
!> Run 2 (alpha = 0):    the linear chain, whose measured mode frequencies must match
!>                       w_k = 2 sin(k pi / (2 (N + 1))).
module fput_model
  use mech_kinds, only: dp, pi
  implicit none
  integer, parameter :: n = 32
  real(dp) :: alpha = 0.25_dp
  real(dp) :: smat(n, n)          ! smat(k, j) = sqrt(2/(N+1)) sin(j k pi / (N+1))
  real(dp) :: wk(n)               ! normal-mode frequencies
contains
  subroutine setup()
    integer :: j, k
    do k = 1, n
      wk(k) = 2*sin(k*pi/(2*(n + 1)))
      do j = 1, n
        smat(k, j) = sqrt(2.0_dp/(n + 1))*sin(j*k*pi/(n + 1))
      end do
    end do
  end subroutine setup

  !> Force on each mass (unit masses and spring constant), walls q_0 = q_(N+1) = 0.
  subroutine accel(q, a)
    real(dp), intent(in) :: q(:)
    real(dp), intent(out) :: a(:)
    real(dp) :: d(0:n)
    integer :: j
    d(0) = q(1)
    do j = 1, n - 1
      d(j) = q(j + 1) - q(j)
    end do
    d(n) = -q(n)
    do j = 1, n
      a(j) = d(j) + alpha*d(j)**2 - d(j - 1) - alpha*d(j - 1)**2
    end do
  end subroutine accel

  !> Total energy: kinetic plus the spring energies d^2/2 + alpha d^3/3.
  pure function hamiltonian(q, p) result(h)
    real(dp), intent(in) :: q(:), p(:)
    real(dp) :: h, d(0:n)
    integer :: j
    d(0) = q(1)
    do j = 1, n - 1
      d(j) = q(j + 1) - q(j)
    end do
    d(n) = -q(n)
    h = 0
    do j = 1, n
      h = h + p(j)**2/2
    end do
    do j = 0, n
      h = h + d(j)**2/2 + alpha*d(j)**3/3
    end do
  end function hamiltonian

  !> Normal-mode amplitudes Q_k = sum_j smat(k, j) q_j (written out, no matmul,
  !> so the sum runs in the same order as the Julia version).
  pure function modes(q) result(qk)
    real(dp), intent(in) :: q(:)
    real(dp) :: qk(n)
    integer :: j, k
    do k = 1, n
      qk(k) = 0
      do j = 1, n
        qk(k) = qk(k) + smat(k, j)*q(j)
      end do
    end do
  end function modes

  !> Harmonic energy of each normal mode.
  pure function mode_energies(q, p) result(ek)
    real(dp), intent(in) :: q(:), p(:)
    real(dp) :: ek(n), qk(n), pk(n)
    qk = modes(q)
    pk = modes(p)
    ek = (pk**2 + wk**2*qk**2)/2
  end function mode_energies
end module fput_model

program fput
  use mech_kinds, only: dp, pi, twopi
  use mech_integrators, only: yoshida4_step
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_above, check_summary
  use fput_model
  implicit none

  ! Run 1: the nonlinear chain
  real(dp), parameter :: h = 0.05_dp, t_run = 40000.0_dp, t_sample = 1.0_dp
  integer, parameter :: csv_every = 10      ! write every 10th sample
  ! Run 2: the linear chain
  real(dp), parameter :: h_lin = 0.01_dp, t_lin = 3000.0_dp
  integer, parameter :: probe(6) = [1, 2, 3, 8, 16, 32]

  real(dp) :: q(n), p(n), ek(n), h0, drift, frac, frac_min, t_back, frac_back, other_max
  real(dp) :: qk(n), pk(n), qk_old(n), pk_old(n), s, tcross(6, 200), w_meas(6), t
  integer :: i, j, nsteps, every, ut, ur, ncross(6), m, phase
  character(len=64) :: label

  call setup()

  ! ---- Run 1: alpha = 0.25, q_j = sin(j pi / (N+1)), at rest -----------------
  alpha = 0.25_dp
  do j = 1, n
    q(j) = sin(j*pi/(n + 1))
  end do
  p = 0
  h0 = hamiltonian(q, p)
  drift = 0
  frac_min = 1
  frac_back = 0
  t_back = -1
  other_max = 0
  phase = 0      ! 0: mode 1 still holds most energy, 1: it has lost it, 2: it is back, 3: done
  nsteps = nint(t_run/h)
  every = nint(t_sample/h)
  call csv_open(ut, 'fput_modes.csv', 't,E1,E2,E3,E4,E5,E6,E7,E8,Eharm,H')
  ek = mode_energies(q, p)
  call csv_row(ut, [0.0_dp, ek(1:8), sum(ek), h0])
  do i = 1, nsteps
    call yoshida4_step(accel, q, p, h)
    if (mod(i, every) == 0) then
      t = i*h
      ek = mode_energies(q, p)
      drift = max(drift, abs(hamiltonian(q, p) - h0)/h0)
      frac = ek(1)/sum(ek)
      if (mod(i, every*csv_every) == 0) call csv_row(ut, [t, ek(1:8), sum(ek), hamiltonian(q, p)])
      ! The first cycle: mode 1's share falls below 0.3, comes back above 0.7
      ! (the recurrence, whose peak we record), and falls below 0.3 again. The gap
      ! between the two levels keeps small fast wiggles from counting as a return.
      if (phase < 3) other_max = max(other_max, sum(ek(6:n))/sum(ek))
      select case (phase)
      case (0)
        if (frac < 0.3_dp) phase = 1
      case (1)
        frac_min = min(frac_min, frac)
        if (frac > 0.7_dp) phase = 2
      case (2)
        if (frac > frac_back) then
          frac_back = frac
          t_back = t
        end if
        if (frac < 0.3_dp) phase = 3
      end select
    end if
  end do
  call csv_close(ut)

  ! ---- Run 2: alpha = 0, six modes excited at once ---------------------------
  alpha = 0
  q = 0
  do m = 1, size(probe)
    do j = 1, n
      q(j) = q(j) + sin(j*probe(m)*pi/(n + 1))
    end do
  end do
  p = 0
  ncross = 0
  qk = modes(q)
  pk = modes(p)
  nsteps = nint(t_lin/h_lin)
  do i = 1, nsteps
    qk_old = qk
    pk_old = pk
    call yoshida4_step(accel, q, p, h_lin)
    qk = modes(q)
    pk = modes(p)
    do m = 1, size(probe)
      j = probe(m)
      ! downward zero crossing of Q_k, located by cubic Hermite interpolation (Q_k' = P_k)
      if (qk_old(j) > 0 .and. qk(j) <= 0 .and. ncross(m) < size(tcross, 2)) then
        s = hermite_root(qk_old(j), pk_old(j), qk(j), pk(j), h_lin)
        ncross(m) = ncross(m) + 1
        tcross(m, ncross(m)) = (i - 1)*h_lin + s*h_lin
      end if
    end do
  end do
  do m = 1, size(probe)
    w_meas(m) = twopi*(ncross(m) - 1)/(tcross(m, ncross(m)) - tcross(m, 1))
  end do

  call csv_open(ur, 'fput_results.csv', 'name,value')
  call result_put(ur, 'energy_drift', drift)
  call result_put(ur, 'mode1_fraction_min', frac_min)
  call result_put(ur, 'recurrence_time', t_back)
  call result_put(ur, 'recurrence_fraction', frac_back)
  call result_put(ur, 'modes_6_up_max', other_max)
  do m = 1, size(probe)
    write (label, '(a, i0)') 'w_', probe(m)
    call result_put(ur, trim(label), w_meas(m))
  end do
  call csv_close(ur)

  call check_below('nonlinear run, largest relative change in total energy', drift, 1.0e-6_dp)
  call check_below('energy leaves mode 1 (smallest share before the return)', frac_min, 0.2_dp)
  call check_below('only a few modes take part (largest share of modes 6 to 32 together)', other_max, 0.1_dp)
  call check_above('energy comes back to mode 1 (share at the first return)', frac_back, 0.9_dp)
  do m = 1, size(probe)
    write (label, '(a, i0)') 'linear chain, frequency of mode ', probe(m)
    call check_rel(trim(label), w_meas(m), wk(probe(m)), 1.0e-6_dp)
  end do
  call check_summary('fput')

contains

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

end program fput
