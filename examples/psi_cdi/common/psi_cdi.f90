! psi_cdi: the shared machinery of the psi-normal CDI cases.
!
! Neko's CDI equation for the phase field phi (Neko scalar `s`), with the
! compression term's interface normal taken from a transported signed distance
! psi (scalar `psi`). psi is transported with spectral vanishing viscosity
! (SVV) and re-initialized from phi at a fixed interval: reseeded as a scaled
! phi - 1/2, then relaxed to a distance by the pseudo-time redistancing
! equation. The method, and where each piece comes from, is ../METHOD.md.
!
! Every method value is a required `case.cdi` key (psi_cdi_read). Geometry,
! velocity and the exact solutions belong to the case files.
module psi_cdi
  use neko
  use adv_dealias, only : adv_dealias_t
  use elementwise_filter, only : elementwise_filter_t
  use math, only : sqrt_inplace
  use device_math, only : device_sqrt_inplace
  implicit none
  private

  !> Floor on |grad psi| before it is divided out to make the unit normal. It
  !> must sit above the round-off gradient of a flat field (1.8e-14 for the
  !> constant in the unit test): below it, a flat psi gives a unit normal in a
  !> random direction, whose div(n) ~ 1/h is an exponential source on phi.
  !> Load-bearing; do not lower it.
  real(kind=rp), parameter, public :: GRAD_FLOOR = 1.0e-6_rp
  !> psi carries no physical diffusion.
  real(kind=rp), parameter, public :: LAMBDA_NONE = 1.0e-16_rp
  !> The offset in the inverse-tanh map. Away from the interface the map is
  !> then psi ~ eps ln(exp(|d|/eps) + delta): the distance near the interface
  !> (error ~ eps exp(|d|/eps - 25)), bending over ~eps to a plateau at
  !> +-25 eps. delta is ~1e5 times phi's round-off near 0 and 1 in double
  !> precision, so psi has no cliff where phi saturates. Not so in single
  !> precision, where phi's round-off (~6e-8) exceeds delta.
  real(kind=rp), parameter, public :: PHI_DELTA = real(exp(-25.0_dp), rp)
  !> The CDI compression limit gamma*u_max*dt/h_gll_min. Neko checks only the
  !> advective CFL.
  real(kind=rp), parameter :: C_COMP_MAX = 0.05_rp
  integer, parameter :: REDIST_NSTEPS_MAX = 50000
  integer, parameter, public :: LOG_EVERY = 100

  !> The method values, all from `case.cdi`.
  type, public :: psi_cdi_settings_t
     real(kind=rp) :: eps = 0.0_rp, gamma = 0.0_rp
     real(kind=rp) :: svv_psi_ratio = 0.0_rp, svv_psi_c0 = 0.0_rp
     logical :: reinitialize = .false.
     real(kind=rp) :: reinit_interval = 0.0_rp, seed_scale = 0.0_rp
     real(kind=rp) :: sign_width = 0.0_rp, dtau = 0.0_rp
     real(kind=rp) :: extent_h = 0.0_rp, tau_end = 0.0_rp
     real(kind=rp) :: redist_svv_ratio = 0.0_rp, redist_svv_c0 = 0.0_rp
     integer :: ndir = 2
  end type psi_cdi_settings_t
  type(psi_cdi_settings_t), public :: cfg

  !> Spectral vanishing viscosity, one instance per equation (N_svv and c0
  !> are set per equation).
  type, public :: psi_svv_t
     character(len=24) :: tag = ""
     logical :: ready = .false., implicit = .false.
     integer :: ndir = 2
     real(kind=rp) :: c0 = 0.0_rp, ratio = 2.0_rp, nsvv = 0.0_rp, rho = 0.0_rp
     !> The |c| the viscosity nu = c0 |c| H/N was built with.
     real(kind=rp) :: uref = 1.0_rp
     type(elementwise_filter_t) :: filt
     real(kind=rp), allocatable :: eye(:,:)
     type(c_ptr) :: eye_d = C_NULL_PTR
     type(field_t) :: w1, w2, nu, bass
     type(field_t) :: cg_r, cg_p, cg_q, cg_z
   contains
     procedure, pass(this) :: setup => svv_setup
     procedure, pass(this) :: init => svv_init
     procedure, pass(this) :: local => svv_local
     procedure, pass(this) :: op => svv_op
     procedure, pass(this) :: step_weighted => svv_step_weighted
  end type psi_svv_t

  type(psi_svv_t), public :: svv_psi    ! psi transport
  type(psi_svv_t), public :: svv_redist   ! the redistancing equation

  !> Mesh measures, in-plane: shortest GLL spacing, element edge H, and H/N.
  real(kind=rp), public :: mesh_hgll = 0.0_rp, mesh_helem = 0.0_rp
  real(kind=rp), public :: mesh_hn = 0.0_rp
  logical :: mesh_ready = .false.

  !> coef%mult and the assembled mass as fields, for field_math inner products.
  type(field_t), public :: mult_f, bmass_f
  logical :: mult_ready = .false., bmass_ready = .false.

  type(adv_dealias_t) :: adv_d
  logical :: redist_ready = .false.
  real(kind=rp) :: reinit_next = 0.0_rp, mass0 = 0.0_rp
  integer :: reinit_events = 0
  !> phi's largest undershoot and overshoot since the last `bnd` line
  real(kind=rp) :: worst_under = -huge(0.0_rp), worst_over = -huge(0.0_rp)

  abstract interface
     subroutine redist_report_t(it)
       integer, intent(in) :: it
     end subroutine redist_report_t
  end interface

  public :: psi_cdi_read, measure_mesh, report_resolution, logval
  public :: unit_normal, compression_rhs, cdi_source_term
  public :: cdi_material_properties, smoothed_sign, redist_init, redistance
  public :: redist_bdf_step, seed_from_phi, psi_at_t0, psi_reinit, cdi_compute
  public :: band_grad_stats, col2_raw, copy_raw, field_sqrt, to_host
  public :: to_device, ensure_mult_field, ensure_bmass_field, redist_report_t

contains

  ! ------------------------------------------------------------------------
  ! Settings
  ! ------------------------------------------------------------------------

  !> Read `case.cdi`; `ndir` is the case's in-plane directions (1 on the 1D
  !> slab, else 2). `standalone` is the redistancing-only case (circles): it has
  !> no phase field and no transport, and reads redistancing.tau_end in place of
  !> redistancing.extent_h. A coupled case reads `reinit.interval` and
  !> `redistancing` (with seed_scale) only with reinitialize = true. Keys of
  !> the deleted options stop the run.
  subroutine psi_cdi_read(params, standalone, ndir)
    type(json_file), intent(inout) :: params
    logical, intent(in) :: standalone
    integer, intent(in) :: ndir
    logical :: var_dt
    integer :: i
    character(len=32), parameter :: gone(10) = [character(len=32) :: &
         "case.cdi.normal", "case.cdi.psi_init", "case.cdi.redistance", &
         "case.cdi.svv_phi", "case.cdi.svv_psi_local", "case.cdi.grad_floor", &
         "case.cdi.svv_psi.implicit", "case.cdi.report_every", &
         "case.cdi.band_report_every", "case.cdi.ic"]

    cfg%ndir = ndir
    do i = 1, size(gone)
      if (params%valid_path(trim(gone(i)))) call neko_error(trim(gone(i)) // &
           " is not a key any more (examples/psi_cdi/METHOD.md)")
    end do

    if (.not. standalone) then
      call json_get(params, "case.cdi.epsilon", cfg%eps)
      call json_get(params, "case.cdi.gamma", cfg%gamma)
      call json_get(params, "case.cdi.svv_psi.nsvv_ratio", cfg%svv_psi_ratio)
      call json_get(params, "case.cdi.svv_psi.c0", cfg%svv_psi_c0)
      call json_get(params, "case.cdi.reinitialize", cfg%reinitialize)
      call positive(cfg%eps, "epsilon")
      call positive(cfg%gamma, "gamma")
      call positive(cfg%svv_psi_ratio, "svv_psi.nsvv_ratio")
      call positive(cfg%svv_psi_c0, "svv_psi.c0")
      if (cfg%reinitialize) then
        call json_get(params, "case.cdi.reinit.interval", cfg%reinit_interval)
        call positive(cfg%reinit_interval, "reinit.interval")
        ! psi is set at t = 0, so the first event is one interval in.
        reinit_next = cfg%reinit_interval
        call json_get(params, "case.cdi.redistancing.seed_scale", &
             cfg%seed_scale)
        call positive(cfg%seed_scale, "redistancing.seed_scale")
      else
        if (params%valid_path("case.cdi.reinit")) call neko_error( &
             "case.cdi.reinit is read only with reinitialize = true")
        if (params%valid_path("case.cdi.redistancing")) call neko_error( &
             "case.cdi.redistancing is read only with reinitialize = true")
      end if
    end if
    if (standalone .or. cfg%reinitialize) &
         call read_redistancing(params, standalone)

    call json_get_or_default(params, "case.time.variable_timestep", var_dt, &
         .false.)
    if (var_dt) call neko_error("variable_timestep must be false: Neko sizes " &
         // "dt from the advective CFL and ignores the CDI compression limit")
  end subroutine psi_cdi_read

  !> The redistancing settings: the standalone case and the events read them.
  subroutine read_redistancing(params, standalone)
    type(json_file), intent(inout) :: params
    logical, intent(in) :: standalone

    call json_get(params, "case.cdi.redistancing.sign_width", cfg%sign_width)
    call json_get(params, "case.cdi.redistancing.dtau", cfg%dtau)
    call json_get(params, "case.cdi.redistancing.svv.nsvv_ratio", &
         cfg%redist_svv_ratio)
    call json_get(params, "case.cdi.redistancing.svv.c0", cfg%redist_svv_c0)
    call positive(cfg%sign_width, "redistancing.sign_width")
    call positive(cfg%dtau, "redistancing.dtau")
    call positive(cfg%redist_svv_ratio, "redistancing.svv.nsvv_ratio")
    call positive(cfg%redist_svv_c0, "redistancing.svv.c0")
    if (standalone) then
      call json_get(params, "case.cdi.redistancing.tau_end", cfg%tau_end)
      call positive(cfg%tau_end, "redistancing.tau_end")
    else
      call json_get(params, "case.cdi.redistancing.extent_h", cfg%extent_h)
      call positive(cfg%extent_h, "redistancing.extent_h")
    end if
  end subroutine read_redistancing

  subroutine positive(v, key)
    real(kind=rp), intent(in) :: v
    character(len=*), intent(in) :: key

    if (.not. (v .gt. 0.0_rp)) call neko_error("case.cdi." // key // &
         " must be > 0")
  end subroutine positive

  ! ------------------------------------------------------------------------
  ! Backend helpers: the few operations field_math does not cover
  ! ------------------------------------------------------------------------

  !> a = a * b, where b is one of coef's raw arrays rather than a field_t.
  subroutine col2_raw(a, b, b_d, n)
    type(field_t), intent(inout) :: a
    real(kind=rp), intent(in) :: b(n)
    type(c_ptr), intent(in) :: b_d
    integer, intent(in) :: n

    if (NEKO_BCKND_DEVICE .eq. 1) then
      call device_col2(a%x_d, b_d, n)
    else
      call col2(a%x, b, n)
    end if
  end subroutine col2_raw

  !> a = b, same pairing as col2_raw.
  subroutine copy_raw(a, b, b_d, n)
    type(field_t), intent(inout) :: a
    real(kind=rp), intent(in) :: b(n)
    type(c_ptr), intent(in) :: b_d
    integer, intent(in) :: n

    if (NEKO_BCKND_DEVICE .eq. 1) then
      call device_copy(a%x_d, b_d, n)
    else
      call copy(a%x, b, n)
    end if
  end subroutine copy_raw

  !> a = sqrt(a), elementwise.
  subroutine field_sqrt(a, n)
    type(field_t), intent(inout) :: a
    integer, intent(in) :: n

    if (NEKO_BCKND_DEVICE .eq. 1) then
      call device_sqrt_inplace(a%x_d, n)
    else
      call sqrt_inplace(a%x, n)
    end if
  end subroutine field_sqrt

  subroutine to_host(a, n)
    type(field_t), intent(inout) :: a
    integer, intent(in) :: n

    if (NEKO_BCKND_DEVICE .eq. 1) &
         call device_memcpy(a%x, a%x_d, n, DEVICE_TO_HOST, sync = .true.)
  end subroutine to_host

  subroutine to_device(a, n)
    type(field_t), intent(inout) :: a
    integer, intent(in) :: n

    if (NEKO_BCKND_DEVICE .eq. 1) &
         call device_memcpy(a%x, a%x_d, n, HOST_TO_DEVICE, sync = .true.)
  end subroutine to_device

  subroutine ensure_mult_field(coef)
    type(coef_t), intent(inout) :: coef

    if (mult_ready) return
    call mult_f%init(coef%dof)
    call copy_raw(mult_f, coef%mult, coef%mult_d, coef%dof%size())
    mult_ready = .true.
  end subroutine ensure_mult_field

  !> The assembled mass: SEM's mass matrix is diagonal, so 1/Binv is exact.
  subroutine ensure_bmass_field(coef)
    type(coef_t), intent(inout) :: coef

    if (bmass_ready) return
    call bmass_f%init(coef%dof)
    call copy_raw(bmass_f, coef%Binv, coef%Binv_d, coef%dof%size())
    call field_invcol1(bmass_f, coef%dof%size())
    bmass_ready = .true.
  end subroutine ensure_bmass_field

  ! ------------------------------------------------------------------------
  ! Mesh and reporting
  ! ------------------------------------------------------------------------

  !> Shortest GLL spacing, element edge and H/N, measured once. cfg%ndir = 1
  !> measures along x only (the 1D slab), 2 in-plane (the fields are
  !> z-invariant, so the z spacing limits nothing).
  subroutine measure_mesh(dof)
    type(dofmap_t), intent(in) :: dof
    integer :: i, j, k, e
    real(kind=rp) :: hmin, hel, d2, tmp(1)

    if (mesh_ready) return
    hmin = huge(0.0_rp)
    hel = 0.0_rp
    do e = 1, dof%msh%nelv
      if (cfg%ndir .eq. 1) then
        do i = 1, dof%Xh%lx - 1
          hmin = min(hmin, abs(dof%x%x(i+1,1,1,e) - dof%x%x(i,1,1,e)))
        end do
      else
        do k = 1, dof%Xh%lz
          do j = 1, dof%Xh%ly
            do i = 1, dof%Xh%lx - 1
              d2 = (dof%x%x(i+1,j,k,e) - dof%x%x(i,j,k,e))**2 &
                   + (dof%y%x(i+1,j,k,e) - dof%y%x(i,j,k,e))**2
              hmin = min(hmin, sqrt(d2))
            end do
          end do
        end do
        do k = 1, dof%Xh%lz
          do j = 1, dof%Xh%ly - 1
            do i = 1, dof%Xh%lx
              d2 = (dof%x%x(i,j+1,k,e) - dof%x%x(i,j,k,e))**2 &
                   + (dof%y%x(i,j+1,k,e) - dof%y%x(i,j,k,e))**2
              hmin = min(hmin, sqrt(d2))
            end do
          end do
        end do
      end if
      hel = max(hel, abs(dof%x%x(dof%Xh%lx,1,1,e) - dof%x%x(1,1,1,e)))
    end do
    tmp(1) = hmin
    mesh_hgll = glmin(tmp, 1)
    tmp(1) = hel
    mesh_helem = glmax(tmp, 1)
    mesh_hn = mesh_helem/real(dof%Xh%lx - 1, rp)
    mesh_ready = .true.
  end subroutine measure_mesh

  !> The resolution header of a coupled case, once; stops above the CDI
  !> compression limit.
  subroutine report_resolution(title, dof, dt, umax)
    character(len=*), intent(in) :: title
    type(dofmap_t), intent(in) :: dof
    real(kind=rp), intent(in) :: dt, umax
    real(kind=rp) :: cc
    character(len=LOG_SIZE) :: mess

    call measure_mesh(dof)
    cc = cfg%gamma*umax*dt/mesh_hgll

    call neko_log%section(title)
    write(mess, '(A,I0)') "  polynomial order  : ", dof%Xh%lx - 1
    call neko_log%message(mess)
    call logval("H (element edge)  : ", mesh_helem)
    call logval("H/N               : ", mesh_hn)
    call logval("h_gll_min         : ", mesh_hgll)
    call logval("epsilon           : ", cfg%eps)
    call logval("epsilon/H         : ", cfg%eps/mesh_helem)
    call logval("gamma             : ", cfg%gamma)
    call logval("u_max             : ", umax)
    write(mess, '(A,F5.2,A,E11.4)') "  svv_psi           : N/", &
         cfg%svv_psi_ratio, &
         ", c0 ", cfg%svv_psi_c0
    call neko_log%message(mess)
    call neko_log%message("  psi at t = 0      : inverse tanh of phi")
    if (cfg%reinitialize) then
      call logval("reinit interval   : ", cfg%reinit_interval)
      call logval("seed scale        : ", cfg%seed_scale)
      call logval("redist dtau       : ", cfg%dtau)
      call logval("redist extent / H : ", cfg%extent_h)
      call logval("redist sign width : ", cfg%sign_width)
      write(mess, '(A,F5.2,A,E11.4)') "  redist svv        : N/", &
           cfg%redist_svv_ratio, &
           ", c0 ", cfg%redist_svv_c0
      call neko_log%message(mess)
    else
      call neko_log%message("  reinitialize      : false " // &
           "(built at t = 0, then transported)")
    end if
    call logval("C_comp            : ", cc)
    call logval("C_adv             : ", umax*dt/mesh_hgll)
    call neko_log%end_section()

    if (cc .gt. C_COMP_MAX) call neko_error( &
         "compression CFL gamma*u_max*dt/h_gll_min > 0.05 -- " // &
         "reduce the timestep")
  end subroutine report_resolution

  subroutine logval(label, v)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: v
    character(len=LOG_SIZE) :: mess

    write(mess, '(A,A,E15.7)') "  ", label, v
    call neko_log%message(mess)
  end subroutine logval

  ! ------------------------------------------------------------------------
  ! The normal and the CDI terms
  ! ------------------------------------------------------------------------

  !> n = grad(src)/max(|grad(src)|, GRAD_FLOOR), with the
  !> gradient made continuous first (gather-scatter the sum, divide by the
  !> multiplicity). `w` returns |grad(src)| after the floor.
  subroutine unit_normal(coef, src, g1, g2, g3, w)
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(in) :: src
    type(field_t), intent(inout) :: g1, g2, g3, w
    integer :: n

    n = coef%dof%size()
    if (NEKO_BCKND_DEVICE .eq. 1) then
      call grad(g1%x_d, g2%x_d, g3%x_d, src%x_d, coef)
    else
      call grad(g1%x, g2%x, g3%x, src%x, coef)
    end if
    call coef%gs_h%op(g1, GS_OP_ADD)
    call coef%gs_h%op(g2, GS_OP_ADD)
    call coef%gs_h%op(g3, GS_OP_ADD)
    call col2_raw(g1, coef%mult, coef%mult_d, n)
    call col2_raw(g2, coef%mult, coef%mult_d, n)
    call col2_raw(g3, coef%mult, coef%mult_d, n)

    call field_col3(w, g1, g1, n)
    call field_addcol3(w, g2, g2, n)
    call field_addcol3(w, g3, g3, n)
    call field_sqrt(w, n)
    call field_cpwmax2(w, GRAD_FLOOR, n)
    call field_invcol2(g1, w, n)
    call field_invcol2(g2, w, n)
    call field_invcol2(g3, w, n)
  end subroutine unit_normal

  !> rhs = gamma*umax * div(-phi(1-phi) n), n from `src` (psi), keeping only
  !> n's first cfg%ndir components (after the 3D normalisation). The cases are
  !> one element thick out of plane, where an out-of-plane component turns
  !> layer-to-layer differences in psi into over- and undershoots of phi.
  subroutine compression_rhs(coef, s, src, rhs_s, umax)
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(in) :: s, src
    type(field_t), intent(inout) :: rhs_s
    real(kind=rp), intent(in) :: umax
    type(field_t), pointer :: g1, g2, g3, w
    integer :: ind(4), n

    n = coef%dof%size()
    call neko_scratch_registry%request_field(g1, ind(1), .false.)
    call neko_scratch_registry%request_field(g2, ind(2), .false.)
    call neko_scratch_registry%request_field(g3, ind(3), .false.)
    call neko_scratch_registry%request_field(w, ind(4), .false.)

    call unit_normal(coef, src, g1, g2, g3, w)
    if (cfg%ndir .lt. 3) call field_rzero(g3, n)
    if (cfg%ndir .lt. 2) call field_rzero(g2, n)

    ! w = (phi - 1) phi = -phi(1-phi); field_sub2's second argument is
    ! intent(inout), and `s` may alias `src`.
    call field_copy(w, s, n)
    call field_cadd(w, -1.0_rp, n)
    call field_col2(w, s, n)
    call field_col2(g1, w, n)
    call field_col2(g2, w, n)
    call field_col2(g3, w, n)

    if (NEKO_BCKND_DEVICE .eq. 1) then
      call div(rhs_s%x_d, g1%x_d, g2%x_d, g3%x_d, coef)
    else
      call div(rhs_s%x, g1%x, g2%x, g3%x, coef)
    end if
    call field_cmult(rhs_s, cfg%gamma*umax, n)

    call neko_scratch_registry%relinquish_field(ind)
  end subroutine compression_rhs

  !> The user source terms: phi's compression with the psi normal, and psi's
  !> SVV with the local speed |c| = |u(x, t_n)| as a pointwise factor left of
  !> the assembled operator. svv_psi is built on its first call with
  !> |c| = umax, so the local factor is |u|/umax. `umax` is the flow's peak
  !> speed at t_n.
  subroutine cdi_source_term(scheme_name, rhs, time, umax)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time
    real(kind=rp), intent(in) :: umax
    type(field_t), pointer :: rhs_s, s, psifld, ux, uy, uz, umag
    type(coef_t), pointer :: coef
    integer :: n, ind(1)

    if (scheme_name .ne. 's' .and. scheme_name .ne. 'psi') return
    coef => neko_user_access%case%fluid%c_Xh
    n = coef%dof%size()
    rhs_s => rhs%get_by_index(1)
    psifld => neko_registry%get_field('psi')

    if (scheme_name .eq. 'psi') then
      if (.not. svv_psi%ready) then
        call svv_psi%setup("psi transport", cfg%svv_psi_ratio, cfg%svv_psi_c0, &
             cfg%ndir, .false.)
        call svv_psi%init(coef, real(time%dt, rp), umax)
      end if
      call svv_psi%op(coef, psifld, rhs_s)
      call field_cmult(rhs_s, -1.0_rp, n)
      ux => neko_registry%get_field('u')
      uy => neko_registry%get_field('v')
      uz => neko_registry%get_field('w')
      call neko_scratch_registry%request_field(umag, ind(1), .false.)
      call field_col3(umag, ux, ux, n)
      call field_addcol3(umag, uy, uy, n)
      call field_addcol3(umag, uz, uz, n)
      call field_sqrt(umag, n)
      call field_col2(rhs_s, umag, n)
      call field_cmult(rhs_s, 1.0_rp/svv_psi%uref, n)
      call neko_scratch_registry%relinquish_field(ind)
      return
    end if

    s => neko_registry%get_field('s')
    call compression_rhs(coef, s, psifld, rhs_s, umax)
  end subroutine cdi_source_term

  !> phi's diffusion eps*gamma*umax*fac, which balances compression to hold the
  !> tanh profile. The solve reads s_lambda_tot, which Neko copies from s_lambda
  !> only at init, so both are filled. psi has none.
  subroutine cdi_material_properties(scheme_name, properties, umax, fac)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    real(kind=rp), intent(in) :: umax, fac
    real(kind=rp) :: lam

    if (scheme_name .eq. "fluid") then
      call field_cfill(properties%get("fluid_rho"), 1.0_rp)
      call field_cfill(properties%get("fluid_mu"), 1.0_rp)
    else if (scheme_name .eq. "s") then
      call field_cfill(properties%get('s_cp'), 1.0_rp)
      lam = cfg%eps*cfg%gamma*umax*fac
      call field_cfill(properties%get('s_lambda'), lam)
      call field_cfill(neko_registry%get_field('s_lambda_tot'), lam)
    else if (scheme_name .eq. "psi") then
      call field_cfill(properties%get('psi_cp'), 1.0_rp)
      call field_cfill(properties%get('psi_lambda'), LAMBDA_NONE)
    end if
  end subroutine cdi_material_properties

  ! ------------------------------------------------------------------------
  ! Redistancing: d psi/d tau + w.grad psi = sgn(psi), w = sgn(psi) n
  ! ------------------------------------------------------------------------

  !> sgn(psi) = tanh(psi/(2 width)), width = redistancing.sign_width. Host
  !> loop: no device kernel for tanh here.
  subroutine smoothed_sign(psifld, sgnfld, n, width)
    type(field_t), intent(inout) :: psifld, sgnfld
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: width
    integer :: i

    call to_host(psifld, n)
    do i = 1, n
      sgnfld%x(i,1,1,1) = tanh(psifld%x(i,1,1,1)/(2.0_rp*width))
    end do
    call to_device(sgnfld, n)
  end subroutine smoothed_sign

  !> The dealiasing operator and svv_redist (|c| = 1: the D_mu = |sgn psi| of
  !> svv_step_weighted carries the local speed), once.
  subroutine redist_init(coef)
    type(coef_t), intent(inout) :: coef
    character(len=LOG_SIZE) :: mess

    if (redist_ready) return
    call svv_redist%setup("redistancing", cfg%redist_svv_ratio, &
         cfg%redist_svv_c0, cfg%ndir, .true.)
    call svv_redist%init(coef, cfg%dtau, 1.0_rp)
    call adv_d%init((3*coef%Xh%lx)/2, coef)
    write(mess, '(A,E13.6,A,F6.3)') "  redistancing: dtau=", cfg%dtau, &
         ", pseudo-CFL ", cfg%dtau/mesh_hgll
    call neko_log%message(mess)
    redist_ready = .true.
  end subroutine redist_init

  !> One BDF/EXT update of the redistancing equation without the implicit SVV:
  !> BDF1/EXT1 on step 1, then BDF2/EXT2,
  !>
  !>     psi_hat = (b1 psi^n + b2 psi^{n-1} + dtau (a1 F^n + a2 F^{n-1}))/b0.
  !>
  !> `psi` holds psi^n on entry and psi_hat on exit; returns b0.
  function redist_bdf_step(psi, p1, f0, f1, dtau, it) result(b0)
    type(field_t), intent(inout) :: psi, p1, f0, f1
    real(kind=rp), intent(in) :: dtau
    integer, intent(in) :: it
    real(kind=rp) :: b0, beta(2), a(2)
    integer :: n

    n = psi%size()
    if (it .eq. 1) then
      b0 = 1.0_rp
      beta = [1.0_rp, 0.0_rp]
      a = [1.0_rp, 0.0_rp]
    else
      b0 = 1.5_rp
      beta = [2.0_rp, -0.5_rp]
      a = [2.0_rp, -1.0_rp]
    end if
    call field_cmult(psi, beta(1), n)
    if (it .gt. 1) call field_add2s2(psi, p1, beta(2), n)
    call field_add2s2(psi, f0, dtau*a(1), n)
    if (it .gt. 1) call field_add2s2(psi, f1, dtau*a(2), n)
    call field_cmult(psi, 1.0_rp/b0, n)
  end function redist_bdf_step

  !> `nsteps` pseudo-steps of the redistancing equation, in place, by BDF2/EXT2
  !> with the pointwise-weighted SVV implicit:
  !>
  !>     F^m = sgn(psi^m) - C(w^m) psi^m,   w^m = sgn(psi^m) n(psi^m),
  !>     (B + dtau/b0 D_mu(psi^n) S_vv) psi^{n+1} = B psi_hat.
  !>
  !> w is re-formed from each level's own psi; the lag holds F, never w.
  !> C(w) psi is dealiased on floor(3(N+1)/2) points per direction. The
  !> sign guard: a node whose psi^n disagrees in sign with
  !> `sign_ref` (+-1) keeps psi^n. `report(it)`, if given, runs after each step.
  subroutine redistance(coef, psifld, sign_ref, nsteps, report)
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(inout) :: psifld, sign_ref
    integer, intent(in) :: nsteps
    procedure(redist_report_t), optional :: report
    type(field_t), pointer :: g1, g2, g3, w, lval, d0, p1, f1, cw
    integer :: ind(9), i, it, n, cg_iters
    real(kind=rp) :: b0

    n = psifld%size()
    call neko_scratch_registry%request_field(g1, ind(1), .false.)
    call neko_scratch_registry%request_field(g2, ind(2), .false.)
    call neko_scratch_registry%request_field(g3, ind(3), .false.)
    call neko_scratch_registry%request_field(w, ind(4), .false.)
    call neko_scratch_registry%request_field(lval, ind(5), .false.)
    call neko_scratch_registry%request_field(d0, ind(6), .false.)
    call neko_scratch_registry%request_field(p1, ind(7), .false.)
    call neko_scratch_registry%request_field(f1, ind(8), .false.)
    call neko_scratch_registry%request_field(cw, ind(9), .false.)
    call field_rzero(p1, n)
    call field_rzero(f1, n)

    do it = 1, nsteps
      call unit_normal(coef, psifld, g1, g2, g3, w)
      call smoothed_sign(psifld, lval, n, cfg%sign_width)
      call field_col2(g1, lval, n)
      call field_col2(g2, lval, n)
      call field_col2(g3, lval, n)
      call field_rzero(cw, n)
      call adv_d%compute_scalar(g1, g2, g3, psifld, cw, coef%Xh, coef, n)
      call field_cmult(cw, -1.0_rp, n)
      call coef%gs_h%op(cw, GS_OP_ADD)
      call col2_raw(cw, coef%Binv, coef%Binv_d, n)
      call field_sub2(lval, cw, n)                                  ! F^n

      call field_copy(d0, psifld, n)                                ! psi^n
      b0 = redist_bdf_step(psifld, p1, lval, f1, cfg%dtau, it)        ! psi_hat
      call svv_redist%step_weighted(coef, psifld, d0, cfg%dtau/b0, cg_iters)

      call to_host(psifld, n)
      call to_host(d0, n)
      do i = 1, n
        if (sign(1.0_rp, d0%x(i,1,1,1))*sign_ref%x(i,1,1,1) .lt. 0.0_rp) &
             psifld%x(i,1,1,1) = d0%x(i,1,1,1)
      end do
      call to_device(psifld, n)

      call field_copy(p1, d0, n)
      call field_copy(f1, lval, n)
      if (present(report)) call report(it)
    end do

    call neko_scratch_registry%relinquish_field(ind)
  end subroutine redistance

  ! ------------------------------------------------------------------------
  ! Re-initialization: reseed from phi, then redistance
  ! ------------------------------------------------------------------------

  !> The reseed: psi = seed_scale (phi - 1/2).
  subroutine seed_from_phi(psifld, s)
    type(field_t), intent(inout) :: psifld
    type(field_t), intent(in) :: s
    integer :: n

    n = psifld%size()
    call field_copy(psifld, s, n)
    call field_cadd(psifld, -0.5_rp, n)
    call field_cmult(psifld, cfg%seed_scale, n)
  end subroutine seed_from_phi

  !> The reseed, then redistancing over redistancing.extent_h * H, with
  !> the guard against sgn(phi - 1/2). phi is fixed meanwhile.
  subroutine reseed_and_redistance(coef, s, psifld)
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(inout) :: s, psifld
    type(field_t), pointer :: sg0
    integer :: ind(1), i, n, nsteps

    n = psifld%size()
    nsteps = ceiling(cfg%extent_h*mesh_helem/cfg%dtau - 1.0e-9_rp)
    if (nsteps .gt. REDIST_NSTEPS_MAX) call neko_error( &
         "redistancing needs too many pseudo steps -- raise its dtau")
    call neko_scratch_registry%request_field(sg0, ind(1), .false.)

    call seed_from_phi(psifld, s)

    call to_host(s, n)
    do i = 1, n
      sg0%x(i,1,1,1) = sign(1.0_rp, s%x(i,1,1,1) - 0.5_rp)
    end do
    call redistance(coef, psifld, sg0, nsteps)
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine reseed_and_redistance

  !> psi at t = 0 from phi alone, by inverting the CDI profile
  !> phi = (1 + tanh(psi/(2 eps)))/2:
  !>
  !>     psi = eps ln((phi + delta)/(1 - phi + delta)),
  !>
  !> the signed distance near the interface, levelling off to +-25 eps (see
  !> PHI_DELTA). No
  !> analytic distance is evaluated. Only at t = 0; events use the reseed and
  !> redistancing. Runs in the `initialize` hook (coef is unreachable in
  !> initial_conditions); step 1 is BDF1, so psi's history is clean.
  subroutine psi_at_t0(coef)
    type(coef_t), intent(inout) :: coef
    type(field_t), pointer :: s, psifld
    real(kind=rp) :: gmin, gmean, gmax
    integer :: i, n, nband
    character(len=LOG_SIZE) :: mess

    s => neko_registry%get_field('s')
    psifld => neko_registry%get_field('psi')
    n = psifld%size()
    call to_host(s, n)
    do i = 1, n
      psifld%x(i,1,1,1) = cfg%eps*log((s%x(i,1,1,1) + PHI_DELTA) &
           /(1.0_rp - s%x(i,1,1,1) + PHI_DELTA))
    end do
    call to_device(psifld, n)
    call band_grad_stats(coef, gmin, gmean, gmax, nband)
    write(mess, '(A,I0,A,3(E11.4))') "  psi at t=0 band ", nband, &
         " |grad psi|:", gmin, gmean, gmax
    call neko_log%message(mess)
  end subroutine psi_at_t0

  !> One re-initialization event. It runs after the
  !> scalar step and after the lag update, so it restarts the history (BDF1/
  !> EXT1 next); that restarts phi's history too.
  subroutine psi_reinit(coef, time)
    type(coef_t), intent(inout) :: coef
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: s, psifld, nx, ny, nz, w, g1, g2, g3
    real(kind=rp) :: gmin0, gmean0, gmax0, gmin, gmean, gmax, dn, loc(1)
    integer :: ind(7), i, n, nband
    character(len=LOG_SIZE) :: mess

    s => neko_registry%get_field('s')
    psifld => neko_registry%get_field('psi')
    n = psifld%size()
    reinit_events = reinit_events + 1
    call measure_mesh(coef%dof)
    call redist_init(coef)
    call neko_scratch_registry%request_field(nx, ind(1), .false.)
    call neko_scratch_registry%request_field(ny, ind(2), .false.)
    call neko_scratch_registry%request_field(nz, ind(3), .false.)
    call neko_scratch_registry%request_field(w, ind(4), .false.)
    call neko_scratch_registry%request_field(g1, ind(5), .false.)
    call neko_scratch_registry%request_field(g2, ind(6), .false.)
    call neko_scratch_registry%request_field(g3, ind(7), .false.)

    call band_grad_stats(coef, gmin0, gmean0, gmax0, nband)
    call unit_normal(coef, psifld, nx, ny, nz, w)
    call reseed_and_redistance(coef, s, psifld)
    call band_grad_stats(coef, gmin, gmean, gmax, nband)
    neko_user_access%case%fluid%ext_bdf%nadv = 0
    neko_user_access%case%fluid%ext_bdf%ndiff = 0

    ! ||dn||: how far the event moves the normal the compression term reads
    call unit_normal(coef, psifld, g1, g2, g3, w)
    call to_host(g1, n)
    call to_host(g2, n)
    call to_host(g3, n)
    call to_host(nx, n)
    call to_host(ny, n)
    call to_host(nz, n)
    call to_host(s, n)
    dn = 0.0_rp
    do i = 1, n
      if (s%x(i,1,1,1)*(1.0_rp - s%x(i,1,1,1)) .gt. 1.0e-4_rp) then
        dn = dn + (g1%x(i,1,1,1) - nx%x(i,1,1,1))**2 &
             + (g2%x(i,1,1,1) - ny%x(i,1,1,1))**2 &
             + (g3%x(i,1,1,1) - nz%x(i,1,1,1))**2
      end if
    end do
    loc(1) = dn
    dn = sqrt(glsum(loc, 1))

    write(mess, '(A,I0,A,F9.4,A,I0)') "  reinit event ", reinit_events, &
         " t=", time%t, " band nodes ", nband
    call neko_log%message(mess)
    write(mess, '(A,3(E11.4))') "    |grad psi| before:", gmin0, gmean0, gmax0
    call neko_log%message(mess)
    write(mess, '(A,3(E11.4))') "    |grad psi| after :", gmin, gmean, gmax
    call neko_log%message(mess)
    write(mess, '(A,E11.4)') "    ||dn|| = ", dn
    call neko_log%message(mess)
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine psi_reinit

  ! ------------------------------------------------------------------------
  ! The per-step hook and diagnostics
  ! ------------------------------------------------------------------------

  !> After the scalar step: the SVV guard, the re-initialization timer, and
  !> every LOG_EVERY steps the `bnd` line and the band statistics of
  !> |grad psi|. `bnd` gives phi's undershoot below 0 (-min phi) and its
  !> overshoot above 1 (max phi - 1), each the largest over every step since the
  !> last `bnd` line, and the mass drift at this step. The overshoot is formed
  !> before printing, so it keeps its digits however close max phi is to 1.
  subroutine cdi_compute(time)
    type(time_state_t), intent(in) :: time
    type(coef_t), pointer :: coef
    type(field_t), pointer :: s
    real(kind=rp) :: gmin, gmean, gmax
    integer :: n, nband
    character(len=LOG_SIZE) :: mess

    coef => neko_user_access%case%fluid%c_Xh

    ! svv_psi is built lazily by its own source-term hook: a psi scalar without
    ! a user source_terms entry would never get it.
    if (time%tstep .gt. 1 .and. .not. svv_psi%ready) call neko_error( &
         "svv_psi never initialised -- the psi scalar needs a user " // &
         "source_terms entry in the case file")

    if (cfg%reinitialize) then
      if (time%t .ge. reinit_next) then
        call psi_reinit(coef, time)
        reinit_next = reinit_next + cfg%reinit_interval
      end if
    end if

    s => neko_registry%get_field('s')
    n = s%size()
    call keep_worst(worst_under, -field_glmin(s, n))
    call keep_worst(worst_over, field_glmax(s, n) - 1.0_rp)

    if (mod(time%tstep, LOG_EVERY) .eq. 0 .or. .not. bmass_ready) then
      call ensure_bmass_field(coef)
      if (mass0 .eq. 0.0_rp) mass0 = field_glsc2(s, bmass_f, n)
      write(mess, '(A,I8,A,F8.4,3(A,ES11.3))') "  bnd", time%tstep, &
           " t=", time%t, " under=", worst_under, &
           " over=", worst_over, &
           " dmass=", field_glsc2(s, bmass_f, n)/mass0 - 1.0_rp
      call neko_log%message(mess)
      worst_under = -huge(0.0_rp)
      worst_over = -huge(0.0_rp)
      call band_grad_stats(coef, gmin, gmean, gmax, nband)
      write(mess, '(A,F9.4,A,I0,A,3(E11.4))') "  |grad psi| t=", time%t, &
           " band ", nband, ":", gmin, gmean, gmax
      call neko_log%message(mess)
    end if
  end subroutine cdi_compute

  !> w = max(w, v), but a NaN stays: a diverged step must reach the log.
  subroutine keep_worst(w, v)
    real(kind=rp), intent(inout) :: w
    real(kind=rp), intent(in) :: v
    if (w .eq. w .and. .not. (v .le. w)) w = v
  end subroutine keep_worst

  !> min / mean / max of |grad psi| and the node count, over the interface band
  !> phi(1-phi) > 1e-4, or over every node with `all_nodes` (no phase field).
  subroutine band_grad_stats(coef, gmin, gmean, gmax, nband, all_nodes)
    type(coef_t), intent(inout) :: coef
    real(kind=rp), intent(out) :: gmin, gmean, gmax
    integer, intent(out) :: nband
    logical, intent(in), optional :: all_nodes
    type(field_t), pointer :: s, psifld, g1, g2, g3, w
    integer :: ind(4), i, n
    logical :: every
    real(kind=rp) :: gsum, loc(1)

    every = .false.
    if (present(all_nodes)) every = all_nodes
    psifld => neko_registry%get_field('psi')
    n = psifld%size()
    call neko_scratch_registry%request_field(g1, ind(1), .false.)
    call neko_scratch_registry%request_field(g2, ind(2), .false.)
    call neko_scratch_registry%request_field(g3, ind(3), .false.)
    call neko_scratch_registry%request_field(w, ind(4), .false.)

    if (NEKO_BCKND_DEVICE .eq. 1) then
      call grad(g1%x_d, g2%x_d, g3%x_d, psifld%x_d, coef)
    else
      call grad(g1%x, g2%x, g3%x, psifld%x, coef)
    end if
    call coef%gs_h%op(g1, GS_OP_ADD)
    call coef%gs_h%op(g2, GS_OP_ADD)
    call coef%gs_h%op(g3, GS_OP_ADD)
    call col2_raw(g1, coef%mult, coef%mult_d, n)
    call col2_raw(g2, coef%mult, coef%mult_d, n)
    call col2_raw(g3, coef%mult, coef%mult_d, n)
    call field_col3(w, g1, g1, n)
    call field_addcol3(w, g2, g2, n)
    call field_addcol3(w, g3, g3, n)
    call field_sqrt(w, n)
    call to_host(w, n)
    if (.not. every) then
      s => neko_registry%get_field('s')
      call to_host(s, n)
    end if

    gmin = huge(0.0_rp)
    gmax = 0.0_rp
    gsum = 0.0_rp
    nband = 0
    do i = 1, n
      if (.not. every) then
        if (.not. (s%x(i,1,1,1)*(1.0_rp - s%x(i,1,1,1)) .gt. 1.0e-4_rp)) cycle
      end if
      gmin = min(gmin, w%x(i,1,1,1))
      gmax = max(gmax, w%x(i,1,1,1))
      gsum = gsum + w%x(i,1,1,1)
      nband = nband + 1
    end do
    loc(1) = gmin
    gmin = glmin(loc, 1)
    loc(1) = gmax
    gmax = glmax(loc, 1)
    loc(1) = gsum
    gsum = glsum(loc, 1)
    loc(1) = real(nband, rp)
    nband = nint(glsum(loc, 1))
    gmean = 0.0_rp
    if (nband .gt. 0) then
      gmean = gsum/real(nband, rp)
    else
      gmin = 0.0_rp
    end if
    call neko_scratch_registry%relinquish_field(ind)
  end subroutine band_grad_stats

  ! ------------------------------------------------------------------------
  ! SVV
  ! ------------------------------------------------------------------------

  !> `ratio` is the divisor d in N_svv = N/d; `ndir` the in-plane directions
  !> (1 on the 1D slab); `implicit` sets which bound init checks.
  subroutine svv_setup(this, tag, ratio, c0, ndir, implicit)
    class(psi_svv_t), intent(inout) :: this
    character(len=*), intent(in) :: tag
    real(kind=rp), intent(in) :: ratio, c0
    integer, intent(in) :: ndir
    logical, intent(in) :: implicit

    this%tag = tag
    this%ratio = ratio
    this%c0 = c0
    this%ndir = ndir
    this%implicit = implicit
  end subroutine svv_setup

  !> y = S_vv x, element-local (not yet gathered),
  !> S_vv = D~^T G D~ with D~_l = B Q B^-1 D_l, on the diagonal geometric
  !> factors (exact on an orthogonal mesh; init checks it), nu inside. tnsr3d's
  !> second and third matrices are the transposes of what they apply.
  subroutine svv_local(this, coef, x, y)
    class(psi_svv_t), intent(inout) :: this
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(inout) :: x, y
    integer :: lx, nel, n, dd

    lx = coef%Xh%lx
    nel = coef%msh%nelv
    n = coef%dof%size()
    call field_rzero(y, n)

    do dd = 1, this%ndir
      select case (dd)
      case (1)
        call tnsr3d(this%w1%x, lx, x%x, lx, coef%Xh%dx, this%eye, this%eye, nel)
        call tnsr3d(this%w2%x, lx, this%w1%x, lx, this%filt%fh, this%eye, &
             this%eye, nel)
        call col2_raw(this%w2, coef%G11, coef%G11_d, n)
      case (2)
        call tnsr3d(this%w1%x, lx, x%x, lx, this%eye, coef%Xh%dyt, this%eye, &
             nel)
        call tnsr3d(this%w2%x, lx, this%w1%x, lx, this%eye, this%filt%fht, &
             this%eye, nel)
        call col2_raw(this%w2, coef%G22, coef%G22_d, n)
      end select

      call field_col2(this%w2, this%nu, n)

      select case (dd)
      case (1)
        call tnsr3d(this%w1%x, lx, this%w2%x, lx, this%filt%fht, this%eye, &
             this%eye, nel)
        call tnsr3d(this%w2%x, lx, this%w1%x, lx, coef%Xh%dxt, this%eye, &
             this%eye, nel)
      case (2)
        call tnsr3d(this%w1%x, lx, this%w2%x, lx, this%eye, this%filt%fh, &
             this%eye, nel)
        call tnsr3d(this%w2%x, lx, this%w1%x, lx, this%eye, coef%Xh%dy, &
             this%eye, nel)
      end select

      call field_add2(y, this%w2, n)
    end do
  end subroutine svv_local

  !> y = B^-1 S_vv x, gathered: the strong form a scalar source term wants.
  subroutine svv_op(this, coef, x, y)
    class(psi_svv_t), intent(inout) :: this
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(inout) :: x, y
    integer :: n

    n = coef%dof%size()
    call this%local(coef, x, y)
    call coef%gs_h%op(y, GS_OP_ADD)
    call col2_raw(y, coef%Binv, coef%Binv_d, n)
  end subroutine svv_op

  !> One implicit SVV step with a pointwise weight: the assembled S_vv
  !> left-multiplied at the GLL points by D_mu = |sgn(sref)|, the constant
  !> c0 H/N staying in nu,
  !>
  !>     (B + dt D_mu S_vv) s_new = B s_old.
  !>
  !> D_mu vanishes on the zero set, so a node on it does not move. With
  !> s_new = s_old + D_mu z the system is symmetric,
  !>
  !>     (D_mu B + dt D_mu S_vv D_mu) z = -dt D_mu S_vv s_old,
  !>
  !> solved by CG with the preconditioner 1/(D_mu B), zeroed where D_mu = 0.
  !> A solve that does not reach RTOL in MAXIT iterations, or whose residual
  !> is not a number, stops the run.
  subroutine svv_step_weighted(this, coef, s, sref, dt, iters)
    class(psi_svv_t), intent(inout) :: this
    type(coef_t), intent(inout) :: coef
    type(field_t), intent(inout) :: s, sref
    real(kind=rp), intent(in) :: dt
    integer, intent(out) :: iters
    type(field_t), pointer :: dmu, pinv, t
    real(kind=rp) :: rz, rz_new, alpha, beta, r0
    integer :: ind(3), i, n, it
    logical :: converged
    integer, parameter :: MAXIT = 200
    real(kind=rp), parameter :: RTOL = 1.0e-12_rp

    n = coef%dof%size()
    call neko_scratch_registry%request_field(dmu, ind(1), .false.)
    call neko_scratch_registry%request_field(pinv, ind(2), .false.)
    call neko_scratch_registry%request_field(t, ind(3), .false.)

    call to_host(sref, n)
    do i = 1, n
      dmu%x(i,1,1,1) = abs(tanh(sref%x(i,1,1,1)/(2.0_rp*cfg%sign_width)))
      if (dmu%x(i,1,1,1) .ge. tiny(1.0_rp)) then
        pinv%x(i,1,1,1) = 1.0_rp/dmu%x(i,1,1,1)
      else
        pinv%x(i,1,1,1) = 0.0_rp
      end if
    end do
    call to_device(dmu, n)
    call to_device(pinv, n)
    call field_invcol2(pinv, this%bass, n)

    ! r = -dt D_mu S_vv s_old, the residual at z = 0
    call this%local(coef, s, this%cg_r)
    call coef%gs_h%op(this%cg_r, GS_OP_ADD)
    call field_cmult(this%cg_r, -dt, n)
    call field_col2(this%cg_r, dmu, n)
    r0 = sqrt(field_glsc3(this%cg_r, mult_f, this%cg_r, n))

    call field_col3(this%cg_z, this%cg_r, pinv, n)
    call field_copy(this%cg_p, this%cg_z, n)
    rz = field_glsc3(this%cg_r, mult_f, this%cg_z, n)

    iters = 0
    converged = r0 .eq. 0.0_rp
    if (r0 .gt. 0.0_rp) then
      do it = 1, MAXIT
        ! q = D_mu (B p + dt S_vv t), t = D_mu p, which is also s's increment
        call field_col3(t, dmu, this%cg_p, n)
        call this%local(coef, t, this%cg_q)
        call coef%gs_h%op(this%cg_q, GS_OP_ADD)
        call field_cmult(this%cg_q, dt, n)
        call field_addcol3(this%cg_q, this%bass, this%cg_p, n)
        call field_col2(this%cg_q, dmu, n)

        alpha = rz/field_glsc3(this%cg_q, mult_f, this%cg_p, n)
        call field_add2s2(s, t, alpha, n)
        call field_add2s2(this%cg_r, this%cg_q, -alpha, n)
        iters = it
        converged = sqrt(field_glsc3(this%cg_r, mult_f, this%cg_r, n)) &
             .le. RTOL*r0
        if (converged) exit
        call field_col3(this%cg_z, this%cg_r, pinv, n)
        rz_new = field_glsc3(this%cg_r, mult_f, this%cg_z, n)
        beta = rz_new/rz
        rz = rz_new
        call field_add2s1(this%cg_p, this%cg_z, beta, n)
      end do
    end if

    call neko_scratch_registry%relinquish_field(ind)
    if (.not. converged) call neko_error("the weighted SVV solve (CG) did " &
         // "not converge in 200 iterations")
  end subroutine svv_step_weighted

  !> Build the operator once with |c| = uref, check it, and refuse an explicit
  !> instance whose dt*rho exceeds 0.4 (BDF3/EXT3 carries a real negative
  !> eigenvalue up to 0.952; the rest of that budget is for advection and
  !> compression).
  subroutine svv_init(this, coef, dt, uref)
    class(psi_svv_t), intent(inout) :: this
    type(coef_t), intent(inout), target :: coef
    real(kind=rp), intent(in) :: dt, uref
    type(field_t), pointer :: p, q, sp, bfld
    real(kind=rp), allocatable :: trans(:)
    real(kind=rp) :: tmp(1), h_elem, gdiag, goff, ref, sym1, sym2, nul, nrm
    integer :: ind(4), i, e, lx, nel, n, it
    character(len=LOG_SIZE) :: mess

    lx = coef%Xh%lx
    nel = coef%msh%nelv
    n = coef%dof%size()
    this%nsvv = real(lx - 1, rp)/this%ratio
    this%uref = uref

    call ensure_mult_field(coef)

    ! The power kernel (k/N)^N_svv as a modal transfer function; Neko's
    ! elementwise filter builds V diag(sigma) V^-1 from it.
    allocate(trans(lx))
    do i = 1, lx
      trans(i) = (real(i - 1, rp)/real(lx - 1, rp))**this%nsvv
    end do
    call this%filt%init_from_components(coef, "nonBoyd", trans)
    deallocate(trans)

    allocate(this%eye(lx, lx))
    this%eye = 0.0_rp
    do i = 1, lx
      this%eye(i,i) = 1.0_rp
    end do
    if (NEKO_BCKND_DEVICE .eq. 1) then
      call device_map(this%eye, this%eye_d, lx*lx)
      call device_memcpy(this%eye, this%eye_d, lx*lx, HOST_TO_DEVICE, &
           sync = .true.)
    end if

    call this%w1%init(coef%dof)
    call this%w2%init(coef%dof)
    call this%nu%init(coef%dof)
    call this%bass%init(coef%dof)
    call this%cg_r%init(coef%dof)
    call this%cg_p%init(coef%dof)
    call this%cg_q%init(coef%dof)
    call this%cg_z%init(coef%dof)

    tmp(1) = max(maxval(abs(coef%G12)), maxval(abs(coef%G13)), &
         maxval(abs(coef%G23)))
    goff = glmax(tmp, 1)
    tmp(1) = max(maxval(abs(coef%G11)), maxval(abs(coef%G22)), &
         maxval(abs(coef%G33)))
    gdiag = glmax(tmp, 1)
    if (goff .gt. 1.0e-10_rp*gdiag) call neko_error( &
         "svv_local drops G12/G13/G23, which this mesh is not entitled to")

    ! nu = c0 |c| H/N, H the element edge (2 J_e^(1/d) on these uniform,
    ! one-element-thick meshes, without the z extent).
    h_elem = 0.0_rp
    do e = 1, nel
      h_elem = max(h_elem, abs(coef%dof%x%x(lx,1,1,e) - coef%dof%x%x(1,1,1,e)))
    end do
    tmp(1) = h_elem
    h_elem = glmax(tmp, 1)
    call field_cfill(this%nu, this%c0*uref*h_elem/real(lx - 1, rp), n)

    call copy_raw(this%bass, coef%Binv, coef%Binv_d, n)
    call field_invcol1(this%bass, n)

    this%ready = .true.

    ! Self-checks on both backends: symmetry with two continuous pseudo-random
    ! fields, the nullspace with a constant, and rho(B^-1 S_vv) by power
    ! iteration (self-adjoint in the B inner product, converges from below).
    call neko_scratch_registry%request_field(p, ind(1), .false.)
    call neko_scratch_registry%request_field(q, ind(2), .false.)
    call neko_scratch_registry%request_field(sp, ind(3), .false.)
    call neko_scratch_registry%request_field(bfld, ind(4), .false.)
    call copy_raw(bfld, coef%B, coef%B_d, n)

    do i = 1, n
      p%x(i,1,1,1) = sin(real(i, rp))
      q%x(i,1,1,1) = cos(1.7_rp*real(i, rp))
    end do
    call to_device(p, n)
    call to_device(q, n)
    call coef%gs_h%op(p, GS_OP_ADD)
    call col2_raw(p, coef%mult, coef%mult_d, n)
    call coef%gs_h%op(q, GS_OP_ADD)
    call col2_raw(q, coef%mult, coef%mult_d, n)

    call this%local(coef, p, sp)
    sym1 = field_glsc2(q, sp, n)
    ref = max(abs(field_glmax(sp, n)), abs(field_glmin(sp, n)))
    call this%local(coef, q, sp)
    sym2 = field_glsc2(p, sp, n)

    call field_rone(q, n)
    call this%local(coef, q, sp)
    nul = max(abs(field_glmax(sp, n)), abs(field_glmin(sp, n)))

    do it = 1, 300
      call this%local(coef, p, sp)
      this%rho = field_glsc2(p, sp, n)/field_glsc3(p, bfld, p, n)
      call field_copy(p, sp, n)
      call coef%gs_h%op(p, GS_OP_ADD)
      call col2_raw(p, coef%Binv, coef%Binv_d, n)
      nrm = sqrt(field_glsc3(p, bfld, p, n))
      if (nrm .gt. 0.0_rp) call field_cmult(p, 1.0_rp/nrm, n)
    end do
    call neko_scratch_registry%relinquish_field(ind)

    call neko_log%section("SVV operator: " // trim(this%tag))
    write(mess, '(A,F6.2,A,F8.4)') "  N_svv = N/", this%ratio, " = ", this%nsvv
    call neko_log%message(mess)
    call logval("c0               : ", this%c0)
    call logval("nu = c0|c|H/N    : ", this%c0*uref*h_elem/real(lx - 1, rp))
    call logval("|S_vv 1|/|S_vv p|: ", nul/ref)
    call logval("symmetry defect  : ", &
         abs(sym1 - sym2)/max(abs(sym1), abs(sym2)))
    call logval("rho(B^-1 S_vv)   : ", this%rho)
    if (this%implicit) then
      call logval("dt*rho (kappa-1) : ", dt*this%rho)
    else
      call logval("dt*rho (limit .4): ", dt*this%rho)
    end if
    call neko_log%end_section()

    if (nul .gt. 1.0e-10_rp*ref) call neko_error( &
         "SVV operator does not annihilate constants -- " // &
         "it would not conserve mass")
    if (abs(sym1 - sym2) .gt. 1.0e-10_rp*max(abs(sym1), abs(sym2))) &
         call neko_error("SVV operator is not symmetric -- " // &
         "check the tnsr3d transposes")
    if (.not. this%implicit .and. dt*this%rho .gt. 0.4_rp) call neko_error( &
         "explicit svv_psi needs dt*rho <= 0.4 -- reduce the timestep")
  end subroutine svv_init

end module psi_cdi
