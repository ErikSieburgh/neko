! A 1D slab carried by a uniform flow u = 1 across a periodic domain, with
! Neko's CDI compression normal taken from a transported signed distance psi. One element row in y and z: every operator
! here acts along x only (ndir = 1). The machinery is ../common/psi_cdi.f90.
! Configuration and results: README.md.
module user
  use neko
  use psi_cdi
  implicit none

  !> The slab: half-width 0.2 about x = 0.5; the flow, u = 1 along x, set by
  !> the case file's uniform fluid initial condition.
  real(kind=rp), parameter :: slab_halfwidth = 0.2_rp, u_adv = 1.0_rp
  logical :: reported = .false.

contains

  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup => startup
    user%initialize => initialize
    user%compute => compute
    user%source_term => source_term
    user%material_properties => material_properties
    user%initial_conditions => initial_conditions
  end subroutine user_setup

  subroutine startup(params)
    type(json_file), intent(inout) :: params

    call psi_cdi_read(params, .false., 1)
  end subroutine startup

  !> Build psi from phi before the first step; psi is zero until here.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time

    if (cfg%reinitialize) call psi_build(neko_user_access%case%fluid%c_Xh)
  end subroutine initialize

  subroutine compute(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: s

    if (.not. reported) then
      s => neko_registry%get_field('s')
      call report_resolution("1D advecting slab, CDI with a transported normal", &
           s%dof, time%dt, u_adv)
      reported = .true.
    end if
    call cdi_compute(time)
  end subroutine compute

  subroutine source_term(scheme_name, rhs, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time

    call cdi_source_term(scheme_name, rhs, time, u_adv)
  end subroutine source_term

  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call cdi_material_properties(scheme_name, properties, u_adv, 1.0_rp)
  end subroutine material_properties

  !> phi from the slab distance; psi zero for psi_build when re-initializing,
  !> else the distance (periodic in x for this half-width).
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: f
    real(kind=rp) :: dist
    integer :: i

    if (scheme_name .ne. 's' .and. scheme_name .ne. 'psi') return
    f => fields%items(1)%ptr

    if (scheme_name .eq. 'psi') then
      if (cfg%reinitialize) then
        do i = 1, f%dof%size()
          f%x(i,1,1,1) = 0.0_rp
        end do
      else
        do i = 1, f%dof%size()
          f%x(i,1,1,1) = slab_halfwidth - abs(f%dof%x(i,1,1,1) - 0.5_rp)
        end do
      end if
    else
      do i = 1, f%dof%size()
        dist = slab_halfwidth - abs(f%dof%x(i,1,1,1) - 0.5_rp)
        f%x(i,1,1,1) = 0.5_rp*(1.0_rp + tanh(dist/(2.0_rp*cfg%eps)))
      end do
      ! The tanh saturates to exactly 0 or 1 far from the interface, where the
      ! compression flux phi(1-phi) then vanishes identically; the logistic
      ! tail keeps it positive.
      do i = 1, f%dof%size()
        dist = slab_halfwidth - abs(f%dof%x(i,1,1,1) - 0.5_rp)
        if (f%x(i,1,1,1) .eq. 0.0_rp) then
          f%x(i,1,1,1) = exp(dist/cfg%eps)
        else if (f%x(i,1,1,1) .eq. 1.0_rp) then
          f%x(i,1,1,1) = 1.0_rp - exp(-dist/cfg%eps)
        end if
      end do
    end if

    if ((NEKO_BCKND_DEVICE .eq. 1) .or. (NEKO_BCKND_HIP .eq. 1) &
         .or. (NEKO_BCKND_OPENCL .eq. 1)) then
      call device_memcpy(f%x, f%x_d, f%dof%size(), HOST_TO_DEVICE, sync = .true.)
    end if
  end subroutine initial_conditions

end module user
