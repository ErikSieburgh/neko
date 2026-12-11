! Unit tests of ../common/psi_cdi.f90, as a makeneko user file (pFUnit is not
! part of this build). Each check has an answer that is exact by construction
! and does not come from the old code. `case.test` selects:
!
!   "unit"  U1-U9 on the case's mesh; logs `PASS <id> ...`, stops at the first
!           failure with neko_error.
!   "line"  V4: redistancing a straight line psi = x - x0, x0 off-node. Without
!           dealiasing a line is a discrete steady state; with it the drift
!           must vanish under refinement. Logs `LINE N=<N> drift=<rate>`;
!           run_tests.sh compares N = 4, 6, 8.
!   "guard" trips the guard named by `case.guard` (a death test): the run must
!           stop with that guard's neko_error, which run_tests.sh checks. The
!           guards on the case keys trip in startup and run as "unit".
!
! The checks run in `initialize` (coef is unreachable in `startup`); the case
! files run zero time steps.
module user
  use neko
  use psi_cdi
  implicit none

  character(len=:), allocatable :: test_mode, guard
  type(psi_svv_t) :: tsvv

contains

  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup => startup
    user%initialize => initialize
    user%material_properties => material_properties
    user%initial_conditions => initial_conditions
  end subroutine user_setup

  subroutine startup(params)
    type(json_file), intent(inout) :: params

    call json_get(params, "case.test", test_mode)
    if (test_mode .eq. "guard") call json_get(params, "case.guard", guard)
    call psi_cdi_read(params, .false., 2)
  end subroutine startup

  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call cdi_material_properties(scheme_name, properties, 1.0_rp, 1.0_rp)
  end subroutine material_properties

  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: f

    if (scheme_name .ne. 's' .and. scheme_name .ne. 'psi') return
    f => fields%items(1)%ptr
    f%x = 0.5_rp
    call to_device(f, f%size())
  end subroutine initial_conditions

  subroutine check(id, ok, val, what)
    character(len=*), intent(in) :: id, what
    logical, intent(in) :: ok
    real(kind=rp), intent(in) :: val
    character(len=LOG_SIZE) :: mess

    write(mess, '(A,1X,A,1X,A,1X,E10.3)') merge("PASS", "FAIL", ok), id, what, val
    call neko_log%message(mess)
    if (.not. ok) call neko_error("psi_cdi test " // id // " failed: " // what)
  end subroutine check

  !> f = g(x, y) on the nodes.
  subroutine fill(f, kind, a, b, c)
    type(field_t), intent(inout) :: f
    integer, intent(in) :: kind
    real(kind=rp), intent(in) :: a, b, c
    integer :: i
    real(kind=rp) :: x, y

    do i = 1, f%size()
      x = f%dof%x%x(i,1,1,1)
      y = f%dof%y%x(i,1,1,1)
      select case (kind)
      case (0)
        f%x(i,1,1,1) = a*x + b*y + c
      case (1)
        f%x(i,1,1,1) = sin(a*x + 0.3_rp)*cos(b*y + 0.1_rp) + c
      end select
    end do
    call to_device(f, f%size())
  end subroutine fill

  subroutine initialize(time)
    type(time_state_t), intent(in) :: time
    type(coef_t), pointer :: coef

    coef => neko_user_access%case%fluid%c_Xh
    call measure_mesh(coef%dof)
    call ensure_mult_field(coef)
    call ensure_bmass_field(coef)
    if (test_mode .eq. "unit") then
      call test_svv(coef)
      call test_normal(coef)
      call test_compression(coef)
      call test_sgn_bdf_seed(coef, time)
      call test_band(coef)
    else if (test_mode .eq. "line") then
      call test_line(coef)
    else if (test_mode .eq. "guard") then
      call trip_guard(coef, time)
    else
      call neko_error("case.test must be 'unit', 'line' or 'guard'")
    end if
  end subroutine initialize

  !> U1: S_vv symmetric, constants in its nullspace, the filter's eigenvalues
  !> (k/N)^{N_svv} on the Legendre modes.
  !> U2: step_weighted leaves nodes with D_mu = 0 bitwise unchanged and solves
  !> (B + dt D_mu S_vv) s_new = B s_old to the CG tolerance.
  subroutine test_svv(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: p, q, sp, s0, s1, sref, r
    integer :: ind(7), i, k, lx, n, it
    real(kind=rp) :: sym, nul, ref, err, sig, nrm, dmu
    real(kind=rp), allocatable :: leg(:,:), y(:)

    n = coef%dof%size()
    lx = coef%Xh%lx
    call tsvv%setup("U1", 2.0_rp, 0.1_rp, 2, .true.)
    call tsvv%init(coef, 1.0e-3_rp, 1.0_rp)
    call neko_scratch_registry%request_field(p, ind(1), .false.)
    call neko_scratch_registry%request_field(q, ind(2), .false.)
    call neko_scratch_registry%request_field(sp, ind(3), .false.)
    call neko_scratch_registry%request_field(s0, ind(4), .false.)
    call neko_scratch_registry%request_field(s1, ind(5), .false.)
    call neko_scratch_registry%request_field(sref, ind(6), .false.)
    call neko_scratch_registry%request_field(r, ind(7), .false.)

    call to_host(bmass_f, n)
    call fill(p, 1, 5.0_rp, 3.0_rp, 0.2_rp)
    call fill(q, 1, 2.0_rp, 7.0_rp, -0.4_rp)
    call tsvv%local(coef, p, sp)
    ref = max(abs(field_glmax(sp, n)), abs(field_glmin(sp, n)))
    ! |q.Sp - p.Sq| on the round-off scale |q| |Sp| (q.Sp itself cancels)
    sym = field_glsc2(q, sp, n)
    nrm = sqrt(field_glsc2(q, q, n)*field_glsc2(sp, sp, n))
    call tsvv%local(coef, q, sp)
    sym = abs(sym - field_glsc2(p, sp, n))/nrm
    call check("U1", sym .le. 1.0e-12_rp, sym, "S_vv symmetry defect")
    call field_rone(q, n)
    call tsvv%local(coef, q, sp)
    nul = max(abs(field_glmax(sp, n)), abs(field_glmin(sp, n)))/ref
    call check("U1", nul .le. 1.0e-12_rp, nul, "|S_vv 1|/|S_vv p|")

    allocate(leg(lx, 0:lx-1), y(lx))
    leg(:, 0) = 1.0_rp
    leg(:, 1) = coef%Xh%zg(:, 1)
    do k = 1, lx - 2
      leg(:, k+1) = (real(2*k + 1, rp)*coef%Xh%zg(:, 1)*leg(:, k) &
           - real(k, rp)*leg(:, k-1))/real(k + 1, rp)
    end do
    err = 0.0_rp
    do k = 0, lx - 1
      sig = (real(k, rp)/real(lx - 1, rp))**tsvv%nsvv
      y = matmul(tsvv%filt%fh, leg(:, k))
      err = max(err, maxval(abs(y - sig*leg(:, k))))
    end do
    call check("U1", err .le. 1.0e-12_rp, err, "filter eigenvalue (k/N)^Nsvv")

    ! U2: D_mu = |tanh(sref/(2 w))| vanishes on the node line x = 0.5
    call fill(sref, 0, 1.0_rp, 0.0_rp, -0.5_rp)
    call fill(s0, 1, 4.0_rp, 6.0_rp, 0.0_rp)
    call field_copy(s1, s0, n)
    call tsvv%step_weighted(coef, s1, sref, 0.05_rp, it)
    call to_host(s1, n)
    err = 0.0_rp
    do i = 1, n
      if (abs(tanh(sref%x(i,1,1,1)/(2.0_rp*cfg%sign_width))) .lt. tiny(1.0_rp)) &
           err = max(err, abs(s1%x(i,1,1,1) - s0%x(i,1,1,1)))
    end do
    call check("U2", err .eq. 0.0_rp, err, "D_mu = 0 nodes unchanged")
    ! residual B (s1 - s0) + dt D_mu S_vv s1, against dt D_mu S_vv s0
    call tsvv%local(coef, s0, r)
    call coef%gs_h%op(r, GS_OP_ADD)
    call tsvv%local(coef, s1, sp)
    call coef%gs_h%op(sp, GS_OP_ADD)
    call to_host(r, n)
    call to_host(sp, n)
    call to_host(s0, n)
    nrm = 0.0_rp
    err = 0.0_rp
    do i = 1, n
      dmu = abs(tanh(sref%x(i,1,1,1)/(2.0_rp*cfg%sign_width)))
      nrm = max(nrm, abs(0.05_rp*dmu*r%x(i,1,1,1)))
      err = max(err, abs(bmass_f%x(i,1,1,1)*(s1%x(i,1,1,1) - s0%x(i,1,1,1)) &
           + 0.05_rp*dmu*sp%x(i,1,1,1)))
    end do
    err = err/nrm
    call check("U2", err .le. 1.0e-11_rp, err, "weighted SVV step residual")
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine test_svv

  !> U3: a zero field gives n = 0 exactly; a constant gives only round-off
  !> under the floor; a linear field gives its exact unit vector (GLL
  !> differentiation is exact on linears).
  subroutine test_normal(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: f, g1, g2, g3, w
    integer :: ind(5), n
    real(kind=rp) :: err

    n = coef%dof%size()
    call neko_scratch_registry%request_field(f, ind(1), .false.)
    call neko_scratch_registry%request_field(g1, ind(2), .false.)
    call neko_scratch_registry%request_field(g2, ind(3), .false.)
    call neko_scratch_registry%request_field(g3, ind(4), .false.)
    call neko_scratch_registry%request_field(w, ind(5), .false.)

    call field_rzero(f, n)
    call unit_normal(coef, f, g1, g2, g3, w)
    err = max(field_glmax(g1, n), -field_glmin(g1, n), field_glmax(g2, n), &
         -field_glmin(g2, n), field_glmax(g3, n), -field_glmin(g3, n))
    call check("U3", err .eq. 0.0_rp, err, "zero field: n = 0")

    call field_rone(f, n)
    call unit_normal(coef, f, g1, g2, g3, w)
    err = max(field_glmax(g1, n), -field_glmin(g1, n), field_glmax(g2, n), &
         -field_glmin(g2, n))
    ! a constant's round-off gradient (~1e-14 here) stays under GRAD_FLOOR, so
    ! |n| = |grad|/GRAD_FLOOR << 1: no random unit normal on a flat field
    call check("U3", err .le. 1.0e-6_rp, err, "constant field: |n| (floor)")

    call fill(f, 0, 0.6_rp, -0.8_rp, 0.1_rp)
    call unit_normal(coef, f, g1, g2, g3, w)
    call field_cadd(g1, -0.6_rp, n)
    call field_cadd(g2, 0.8_rp, n)
    err = max(field_glmax(g1, n), -field_glmin(g1, n), field_glmax(g2, n), &
         -field_glmin(g2, n), field_glmax(g3, n), -field_glmin(g3, n))
    ! exact up to the derivative's round-off, |D| |psi| eps ~ 30 * 1.5 * 2.2e-16
    call check("U3", err .le. 1.0e-13_rp, err, "linear field: n exact")
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine test_normal

  !> U9: the compression uses only n's first cfg%ndir components, with phi
  !> varying in x, y and z. psi = z (normal out of plane) gives rhs = 0 up to
  !> the derivative's round-off; psi = 0.6x - 0.8y + 0.5z gives the rhs of
  !> 0.6x - 0.8y over |grad psi| (n is normalised in 3D, then cut); with
  !> ndir = 1, psi = y gives rhs = 0 too. Without the cut each rhs is O(1).
  subroutine test_compression(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: phi, psi, r1, r2
    integer :: ind(4), n, i, ndir0
    real(kind=rp) :: err, x, y, z

    n = coef%dof%size()
    call neko_scratch_registry%request_field(phi, ind(1), .false.)
    call neko_scratch_registry%request_field(psi, ind(2), .false.)
    call neko_scratch_registry%request_field(r1, ind(3), .false.)
    call neko_scratch_registry%request_field(r2, ind(4), .false.)
    ndir0 = cfg%ndir
    do i = 1, n
      x = phi%dof%x%x(i,1,1,1)
      y = phi%dof%y%x(i,1,1,1)
      z = phi%dof%z%x(i,1,1,1)
      phi%x(i,1,1,1) = 0.5_rp + 0.2_rp*sin(3.0_rp*x)*cos(2.0_rp*y) + 2.0_rp*z
    end do
    call to_device(phi, n)

    cfg%ndir = 2
    call fill_xyz(psi, 0.0_rp, 0.0_rp, 1.0_rp)
    call compression_rhs(coef, phi, psi, r1, 1.0_rp)
    err = max(field_glmax(r1, n), -field_glmin(r1, n))
    call check("U9", err .le. 1.0e-12_rp, err, "psi = z: no out-of-plane part")

    call fill_xyz(psi, 0.6_rp, -0.8_rp, 0.5_rp)
    call compression_rhs(coef, phi, psi, r1, 1.0_rp)
    call fill_xyz(psi, 0.6_rp, -0.8_rp, 0.0_rp)
    call compression_rhs(coef, phi, psi, r2, 1.0_rp)
    call field_add2s2(r1, r2, -1.0_rp/sqrt(1.25_rp), n)
    err = max(field_glmax(r1, n), -field_glmin(r1, n))
    call check("U9", err .le. 1.0e-12_rp, err, "tilted psi: in-plane part kept")

    cfg%ndir = 1
    call fill_xyz(psi, 0.0_rp, 1.0_rp, 0.0_rp)
    call compression_rhs(coef, phi, psi, r1, 1.0_rp)
    err = max(field_glmax(r1, n), -field_glmin(r1, n))
    call check("U9", err .le. 1.0e-12_rp, err, "ndir = 1, psi = y: rhs = 0")
    cfg%ndir = ndir0
    call neko_scratch_registry%relinquish_field(ind)
  contains
    subroutine fill_xyz(f, a, b, c)
      type(field_t), intent(inout) :: f
      real(kind=rp), intent(in) :: a, b, c
      integer :: j
      do j = 1, n
        f%x(j,1,1,1) = a*f%dof%x%x(j,1,1,1) + b*f%dof%y%x(j,1,1,1) &
             + c*f%dof%z%x(j,1,1,1)
      end do
      call to_device(f, n)
    end subroutine fill_xyz
  end subroutine test_compression

  !> U4: smoothed_sign against tanh(psi/(2 w)); U5: the BDF1-then-BDF2/EXT2 update
  !> integrates d psi/d tau = c exactly, and a BDF2/EXT2 step integrates
  !> d psi/d tau = c + k tau exactly; U6: the reseed from phi, and the
  !> history restart after an event.
  subroutine test_sgn_bdf_seed(coef, time)
    type(coef_t), intent(inout) :: coef
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: f, g, p1, f0, f1, d0, ex
    type(field_t), pointer :: s, psifld
    integer :: ind(7), i, it, n
    real(kind=rp) :: err, b0
    real(kind=rp), parameter :: c = 0.3_rp, dtau = 1.0e-2_rp
    real(kind=rp), parameter :: kq = 50.0_rp

    n = coef%dof%size()
    call neko_scratch_registry%request_field(f, ind(1), .false.)
    call neko_scratch_registry%request_field(g, ind(2), .false.)
    call neko_scratch_registry%request_field(p1, ind(3), .false.)
    call neko_scratch_registry%request_field(f0, ind(4), .false.)
    call neko_scratch_registry%request_field(f1, ind(5), .false.)
    call neko_scratch_registry%request_field(d0, ind(6), .false.)
    call neko_scratch_registry%request_field(ex, ind(7), .false.)

    call fill(f, 1, 9.0_rp, 4.0_rp, 0.0_rp)
    call smoothed_sign(f, g, n, cfg%sign_width)
    call to_host(g, n)
    err = 0.0_rp
    do i = 1, n
      err = max(err, abs(g%x(i,1,1,1) - tanh(f%x(i,1,1,1)/(2.0_rp*cfg%sign_width))))
    end do
    call check("U4", err .eq. 0.0_rp, err, "smoothed_sign = tanh(psi/(2 w))")

    ! U5: F = c everywhere; after m steps psi = psi_0 + m dtau c
    call field_copy(ex, f, n)
    call field_cfill(f0, c, n)
    call field_rzero(p1, n)
    call field_rzero(f1, n)
    err = 0.0_rp
    do it = 1, 5
      call field_copy(d0, f, n)
      b0 = redist_bdf_step(f, p1, f0, f1, dtau, it)
      call field_copy(p1, d0, n)
      call field_copy(f1, f0, n)
      call field_copy(g, ex, n)
      call field_cadd(g, real(it, rp)*dtau*c, n)
      call field_sub2(g, f, n)
      err = max(err, field_glmax(g, n), -field_glmin(g, n))
    end do
    call check("U5", err .le. 1.0e-14_rp, err, "BDF2/EXT2 exact on d psi/d tau = c")

    ! U5: second order. F = c + k tau, psi = psi_0 + c tau + k tau^2/2; each
    ! BDF2/EXT2 step starts from the exact psi^n, psi^{n-1}, F^n, F^{n-1} and
    ! is exact (BDF2 on a quadratic, EXT2 on a linear F). EXT1 would miss by
    ! k dtau^2/b0.
    err = 0.0_rp
    do it = 2, 6
      call field_copy(f, ex, n)
      call field_cadd(f, c*tq(it) + 0.5_rp*kq*tq(it)**2, n)
      call field_copy(p1, ex, n)
      call field_cadd(p1, c*tq(it-1) + 0.5_rp*kq*tq(it-1)**2, n)
      call field_cfill(f0, c + kq*tq(it), n)
      call field_cfill(f1, c + kq*tq(it-1), n)
      b0 = redist_bdf_step(f, p1, f0, f1, dtau, it)
      call field_copy(g, ex, n)
      call field_cadd(g, c*tq(it+1) + 0.5_rp*kq*tq(it+1)**2, n)
      call field_sub2(g, f, n)
      err = max(err, field_glmax(g, n), -field_glmin(g, n))
    end do
    call check("U5", err .le. 1.0e-14_rp, err, &
         "BDF2/EXT2 exact on d psi/d tau = c + k tau")

    ! U6: the seed, bitwise
    s => neko_registry%get_field('s')
    psifld => neko_registry%get_field('psi')
    call fill(s, 1, 3.0_rp, 5.0_rp, 0.5_rp)
    call seed_from_phi(psifld, s)
    call to_host(psifld, n)
    ! the expected value goes through memory first: -O3 -march=native would
    ! fuse it into an FMA with the subtraction below and compare against the
    ! unrounded product
    do i = 1, n
      ex%x(i,1,1,1) = (s%x(i,1,1,1) - 0.5_rp)*cfg%seed_scale
    end do
    err = 0.0_rp
    do i = 1, n
      err = max(err, abs(psifld%x(i,1,1,1) - ex%x(i,1,1,1)))
    end do
    call check("U6", err .eq. 0.0_rp, err, "reseed from phi")
    neko_user_access%case%fluid%ext_bdf%nadv = 3
    neko_user_access%case%fluid%ext_bdf%ndiff = 3
    call redist_init(coef)
    call psi_reinit(coef, time)
    err = real(neko_user_access%case%fluid%ext_bdf%nadv &
         + neko_user_access%case%fluid%ext_bdf%ndiff, rp)
    call check("U6", err .eq. 0.0_rp, err, "history counters after an event")

    ! U8: psi_at_t0 inverts the tanh profile of a linear distance d back to d
    call fill(ex, 0, 0.3_rp, -0.4_rp, 0.05_rp)
    call to_host(ex, n)
    do i = 1, n
      s%x(i,1,1,1) = 0.5_rp*(1.0_rp + tanh(ex%x(i,1,1,1)/(2.0_rp*cfg%eps)))
    end do
    call to_device(s, n)
    call psi_at_t0(coef)
    call to_host(psifld, n)
    ! on |d| < 5 eps the offset moves psi off d by at most
    ! eps delta (1 + exp(5)), ~1e-10 here; round-off adds ~1e-15
    err = 0.0_rp
    do i = 1, n
      if (abs(ex%x(i,1,1,1)) .lt. 5.0_rp*cfg%eps) &
           err = max(err, abs(psifld%x(i,1,1,1) - ex%x(i,1,1,1)))
    end do
    call check("U8", err .le. cfg%eps*PHI_DELTA*(1.0_rp + exp(5.0_rp)) &
         + 1.0e-12_rp, err, "inverse tanh map: psi = d")
    call neko_scratch_registry%relinquish_field(ind)
  contains
    pure real(kind=rp) function tq(m)
      integer, intent(in) :: m
      tq = real(m, rp)*dtau
    end function tq
  end subroutine test_sgn_bdf_seed

  !> U7: with no interface (phi = 0 everywhere) the band is empty: nband = 0
  !> and min = mean = 0 rather than huge().
  subroutine test_band(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: s
    real(kind=rp) :: gmin, gmean, gmax
    integer :: nband

    s => neko_registry%get_field('s')
    call field_rzero(s, s%size())
    call band_grad_stats(coef, gmin, gmean, gmax, nband)
    call check("U7", nband .eq. 0 .and. gmin .eq. 0.0_rp .and. &
         gmean .eq. 0.0_rp, real(nband, rp), "empty band: no nodes, min 0")
  end subroutine test_band

  !> Each guard stops the run; reaching the last line is the failure.
  subroutine trip_guard(coef, time)
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    type(coef_t), intent(inout) :: coef
    type(time_state_t), intent(in) :: time
    type(time_state_t) :: later
    type(field_t), pointer :: s, sref
    integer :: ind(2), it

    select case (guard)
    case ("compression_cfl")
      ! gamma u_max dt/h_gll_min with dt = u_max = 1: far above 0.05
      call report_resolution("guard", coef%dof, 1.0_rp, 1.0_rp)
    case ("pseudo_steps")
      ! the case's redistancing.dtau is tiny
      call psi_reinit(coef, time)
    case ("svv_never_initialised")
      later = time
      later%tstep = 2
      call cdi_compute(later)
    case ("offdiagonal_geometry")
      coef%G12 = 1.0_rp
      call tsvv%setup("guard", 2.0_rp, 0.1_rp, 2, .true.)
      call tsvv%init(coef, 1.0e-3_rp, 1.0_rp)
    case ("explicit_svv_dt")
      call tsvv%setup("guard", 2.0_rp, 0.1_rp, 2, .false.)
      call tsvv%init(coef, 1.0e3_rp, 1.0_rp)
    case ("cg_not_converged")
      ! one NaN node: the residual is not a number, so CG cannot converge
      call tsvv%setup("guard", 2.0_rp, 0.1_rp, 2, .true.)
      call tsvv%init(coef, 1.0e-3_rp, 1.0_rp)
      call neko_scratch_registry%request_field(s, ind(1), .false.)
      call neko_scratch_registry%request_field(sref, ind(2), .false.)
      call field_rone(sref, s%size())
      call field_rone(s, s%size())
      call to_host(s, s%size())
      s%x(1,1,1,1) = ieee_value(1.0_rp, ieee_quiet_nan)
      call to_device(s, s%size())
      call tsvv%step_weighted(coef, s, sref, 0.05_rp, it)
    case default
      call neko_error("unknown case.guard " // guard)
    end select
    call neko_error("guard " // guard // " did not stop the run")
  end subroutine trip_guard

  !> V4: psi = x - x0 relaxed for 50 pseudo-steps; the drift rate is
  !> max |psi - psi_0| / (50 dtau) over the nodes |x - x0| < 0.25. The x walls
  !> are needed: on a periodic box the seam is a second zero crossing.
  subroutine test_line(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: psifld, sg0, psi0
    integer :: ind(2), i, n
    real(kind=rp) :: x0, drift, loc(1)
    integer, parameter :: NSTEPS = 50
    character(len=LOG_SIZE) :: mess

    n = coef%dof%size()
    psifld => neko_registry%get_field('psi')
    call neko_scratch_registry%request_field(sg0, ind(1), .false.)
    call neko_scratch_registry%request_field(psi0, ind(2), .false.)
    x0 = 0.5_rp + 0.37_rp*mesh_hn
    call fill(psifld, 0, 1.0_rp, 0.0_rp, -x0)
    call field_copy(psi0, psifld, n)
    do i = 1, n
      sg0%x(i,1,1,1) = sign(1.0_rp, psifld%x(i,1,1,1))
    end do
    call redist_init(coef)
    call redistance(coef, psifld, sg0, NSTEPS)
    call to_host(psifld, n)
    drift = 0.0_rp
    do i = 1, n
      if (abs(psi0%x(i,1,1,1)) .lt. 0.25_rp) &
           drift = max(drift, abs(psifld%x(i,1,1,1) - psi0%x(i,1,1,1)))
    end do
    loc(1) = drift
    drift = glmax(loc, 1)/(real(NSTEPS, rp)*cfg%dtau)
    write(mess, '(A,I0,A,E12.5)') "LINE N=", coef%Xh%lx - 1, " drift=", drift
    call neko_log%message(mess)
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine test_line

end module user
