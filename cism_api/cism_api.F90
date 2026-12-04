!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
!   cism_api.F90 - part of the Community Ice Sheet Model (CISM)
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
!   Copyright (C) 2005-2026
!   CISM contributors - see AUTHORS file for list of contributors
!
!   This file is part of CISM.
!
!   Licensed under the Apache License, Version 2.0 with LLVM Exceptions
!   (the "License"); you may not use this file except in compliance with
!   the License. See the LICENSE file for details.
!
!+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

module cism_api

  ! A host-model interface to the Glissade dycore, for a model that runs CISM as one of its
  !  components and owns the clock, the boundary conditions and the solid Earth (for example
  !  a coupled ice-sheet framework, or a climate model of intermediate complexity).
  !
  ! One cism_t per ice-sheet instance. The host
  !  - calls cism_process_init once (MPI and the log), and cism_process_end at the end;
  !  - starts an instance with cism_init from a CISM config file, settings that override it
  !    (grid, time step, output files, ...) and the initial fields in memory, or from a
  !    CISM restart file;
  !  - before each update, sets the forcing (cism_set_forcing) and, if it changes them, the
  !    bed and sea level (cism_set_bed);
  !  - advances the ice to a time with cism_run (a whole number of CISM time steps);
  !  - reads the state (cism_get_state) and the mass fluxes applied over the last cism_run
  !    (cism_get_fluxes);
  !  - writes CISM's own output files (cism_write_output) and restart files (cism_write_restart).
  !
  ! Fields are exchanged as global arrays without halo cells: inputs (nx, ny) on every task,
  !  outputs (nx, ny) on main_task (gather_var). Units are CISM's (m, m/yr ice, deg C,
  !  mm/yr w.e., W/m^2 positive down); the conversions to the host's units are the host's.
  !
  ! CISM's own [CF forcing] files, if the config has any, are read before each time step,
  !  as cism_driver does; fields set by the host after that are not overwritten until the
  !  forcing file is read again.

  use glimmer_global, only: dp, msg_length
  use glimmer_physcon, only: scyr, rhoi, rhoo
  use glimmer_log
  use glimmer_config
  use glimmer_ncdf
  use glimmer_ncio, only: glimmer_nc_createfile, glimmer_nc_checkwrite_init, closeall_out
  use glimmer_model_registry, only: register_model
  use glissade_types
  use glissade, only: glissade_initialise, glissade_tstep, glissade_diagnostic_variable_solve, &
       glissade_finalise
  use glissade_setup, only: glissade_config
  use glissade_io, only: glissade_io_createall, glissade_io_writeall, glissade_read_forcing, &
       glissade_retrieve_forcing
  use glissade_nc_custom, only: glissade_nc_fillall
  use glissade_diagnostics, only: glissade_write_diagnostics
  use glissade_utils, only: glissade_update_topg_derived, glissade_global_to_local
  use cism_parallel, only: parallel_set_info, gather_var, main_task

  implicit none
  private

  type, public :: cism_setting_t
     ! One config value set by the host: [section] key = value, replacing the config file's.
     ! For a section that occurs several times ([CF output]), the host passes a config file
     !  without it and sets one output stream here.
     character(len=64)  :: section = ''
     character(len=64)  :: key = ''
     character(len=256) :: value = ''
  end type cism_setting_t

  type, public :: cism_t
     type(glissade_global_type), allocatable :: model   ! the Glissade instance (cism_init to cism_end)
     integer  :: nx = 0, ny = 0               ! global grid size (ewn, nsn)
     real(dp) :: dx = 0.d0, dy = 0.d0         ! grid spacing (m)
     real(dp) :: time = 0.d0                  ! model time of the state (yr)
     real(dp) :: tinc = 0.d0                  ! CISM time step (yr)
     real(dp) :: rhoi = 0.d0, rhoo = 0.d0     ! densities of ice and seawater (kg/m^3), as configured
     logical  :: active = .false.             ! between cism_init and cism_end
     ! Mass changes accumulated over the last cism_run (m ice), local arrays with halo cells
     real(dp), dimension(:,:), allocatable :: thck_start, sum_smb, sum_bmb, sum_calving, &
          sum_removal, sum_latmelt
     real(dp) :: run_time = 0.d0              ! length of the last cism_run (yr)
  end type cism_t

  public :: cism_process_init, cism_process_end
  public :: cism_init, cism_set_forcing, cism_set_bed, cism_run, cism_diagnose
  public :: cism_get_state, cism_get_fluxes, cism_write_output, cism_write_restart, cism_end

  logical, save :: mpi_owned = .false.   ! cism_process_init called mpi_init

contains

!=======================================================================

  subroutine cism_process_init(comm, log_file)

    ! Once per process, before the first cism_init: MPI (initialised here unless the host
    !  has done it) and CISM's communicator; CISM's log file (one for all instances).

    use mpi_mod

    integer,          intent(in), optional :: comm      ! CISM's communicator (default MPI_COMM_WORLD)
    character(len=*), intent(in), optional :: log_file  ! CISM's log (default: standard output)

    logical :: initialised
    integer :: ierror, c

    call mpi_initialized(initialised, ierror)
    if (.not. initialised) then
       call mpi_init(ierror)
       mpi_owned = .true.
    endif
    c = MPI_COMM_WORLD
    if (present(comm)) c = comm
    call parallel_set_info(c, 0)

    if (present(log_file)) call open_log(unit=free_unit(), fname=log_file)   ! unit 6 would mean standard output

  end subroutine cism_process_init

!=======================================================================

  subroutine cism_process_end()

    ! After the last cism_end: close the log; finalise MPI if cism_process_init initialised it.

    use mpi_mod

    integer :: ierror

    call close_log
    if (mpi_owned) call mpi_finalize(ierror)
    mpi_owned = .false.

  end subroutine cism_process_end

!=======================================================================

  subroutine cism_init(cism, config_file, time, settings, x1, y1, topg, thck, artm, smb, bheatflx, &
                       restart_file, strict)

    ! Start an instance: read the config file, apply the host's settings, then initialise
    !  Glissade either from the initial fields given here (in memory; a [CF input] file, if
    !  the config names one, is read first and overridden field by field) or from a CISM
    !  restart file (restart_file). Ends with the diagnostic solve, as cism_driver and GLAD do.
    ! strict: a section or key of the config (file or settings) that no code read is fatal
    !  (a misspelt or misplaced option); otherwise a warning, as in cism_driver.

    type(cism_t),         intent(inout)        :: cism
    character(len=*),     intent(in)           :: config_file   ! CISM config file
    real(dp),             intent(in)           :: time          ! start time (yr); a restart takes its own
    type(cism_setting_t), intent(in), optional :: settings(:)   ! config values set by the host
    real(dp), dimension(:),   intent(in), optional :: x1, y1    ! cell-centre coordinates (m)
    real(dp), dimension(:,:), intent(in), optional :: &
         topg,      & ! bed topography (m)
         thck,      & ! ice thickness (m)
         artm,      & ! surface air temperature (deg C)
         smb,       & ! surface mass balance (mm/yr w.e.)
         bheatflx     ! geothermal heat flux (W/m^2, positive down)
    character(len=*),     intent(in), optional :: restart_file  ! CISM restart file to start from
    logical,              intent(in), optional :: strict        ! unused config entries are fatal (default .false.)

    type(ConfigSection), pointer :: config
    type(glissade_input_type) :: input
    type(glimmer_nc_input), pointer :: ic
    character(len=64) :: str
    integer :: k

    if (cism%active) call write_log('cism_init: the instance is already initialised', GM_FATAL)

    ! Config: the file, then the host's settings
    nullify(config)
    call ConfigRead(config_file, config)
    write(str,'(es24.16e3)') time
    call ConfigSetValue(config, 'time', 'tstart', trim(adjustl(str)))
    if (present(settings)) then
       do k = 1, size(settings)
          call ConfigSetValue(config, trim(settings(k)%section), trim(settings(k)%key), &
                              trim(settings(k)%value))
       enddo
    endif

    allocate(cism%model)
    call register_model(cism%model%model_id)
    call glissade_config(cism%model, config)

    ! Restart: read the restart file in place of the input files (as GLAD does)
    if (present(restart_file)) then
       allocate(ic)
       ic%get_time_slice = 1
       ic%nc%filename    = trim(restart_file)
       ic%nc%vars        = ' restart '
       ic%nc%restartfile = .true.
       ic%nc%vars_copy   = ic%nc%vars
       cism%model%funits%in_first => ic
       cism%model%options%restart = STANDARD_RESTART
    endif

    ! Initial fields in memory
    if (present(x1))       input%x1       = x1
    if (present(y1))       input%y1       = y1
    if (present(topg))     input%topg     = topg
    if (present(thck))     input%thck     = thck
    if (present(artm))     input%artm     = artm
    if (present(smb))      input%smb      = smb
    if (present(bheatflx)) input%bheatflx = bheatflx

    call glissade_initialise(cism%model, input=input)
    call CheckSections(config)
    if (present(strict)) then
       if (strict) call check_unused(config)
    endif
    call glissade_nc_fillall(cism%model)

    cism%model%time%time = cism%model%time%tstart
    call glissade_diagnostic_variable_solve(cism%model)
    call glissade_write_diagnostics(cism%model, cism%model%time%time, &
                                    tstep_count = cism%model%time%tstep_count)

    cism%nx   = cism%model%parallel%global_ewn
    cism%ny   = cism%model%parallel%global_nsn
    cism%dx   = cism%model%grid%dew
    cism%dy   = cism%model%grid%dns
    cism%time = cism%model%time%tstart
    cism%tinc = cism%model%time%tinc
    cism%rhoi = rhoi
    cism%rhoo = rhoo
    cism%run_time = 0.d0

    associate(thck_l => cism%model%geometry%thck)
      allocate(cism%thck_start(size(thck_l,1), size(thck_l,2)))
      allocate(cism%sum_smb, cism%sum_bmb, cism%sum_calving, cism%sum_removal, cism%sum_latmelt, &
               mold=cism%thck_start)
    end associate
    cism%thck_start = cism%model%geometry%thck
    call reset_sums(cism)

    cism%active = .true.

  end subroutine cism_init

!=======================================================================

  subroutine cism_set_forcing(cism, smb, artm, bmlt_float, bheatflx)

    ! The surface and basal forcing of the next cism_run, global arrays (nx, ny) on every task.
    ! smb needs smb_input_units = mm_we_per_yr; bmlt_float needs bmlt_float_method = file.

    type(cism_t), intent(inout) :: cism
    real(dp), dimension(:,:), intent(in), optional :: &
         smb,         & ! surface mass balance (mm/yr w.e.)
         artm,        & ! surface air temperature (deg C)
         bmlt_float,  & ! basal melt rate of floating ice (m/yr ice, positive for melt)
         bheatflx       ! geothermal heat flux (W/m^2, positive down)

    call check_active(cism, 'cism_set_forcing')

    associate(model => cism%model)

    if (present(smb)) then
       if (model%climate%smb_input_units /= SMB_INPUT_UNITS_MM_WE_PER_YR) &
            call write_log('cism_set_forcing: smb needs smb_input_units = mm_we_per_yr', GM_FATAL)
       call glissade_global_to_local(smb, model%climate%smb, model%parallel, 'smb')
    endif
    if (present(artm)) &
         call glissade_global_to_local(artm, model%climate%artm, model%parallel, 'artm')
    if (present(bmlt_float)) then
       if (model%basal_melt%bmlt_float_method /= BMLT_FLOAT_METHOD_FILE) &
            call write_log('cism_set_forcing: bmlt_float needs bmlt_float_method = file', GM_FATAL)
       call glissade_global_to_local(bmlt_float, model%basal_melt%bmlt_float_external, model%parallel, &
                                     'bmlt_float')
       model%basal_melt%bmlt_float_external = model%basal_melt%bmlt_float_external / scyr   ! m/yr -> m/s
    endif
    if (present(bheatflx)) &
         call glissade_global_to_local(bheatflx, model%temperature%bheatflx, model%parallel, 'bheatflx')

    end associate

  end subroutine cism_set_forcing

!=======================================================================

  subroutine cism_set_bed(cism, topg, eus)

    ! Bed topography and sea level set by the host (an external solid-Earth or sea-level
    !  model; CISM's own isostasy should be off). Updates the topg halo and the marine
    !  connection mask. The surface, masks and velocities follow at the next time step
    !  (or call cism_diagnose).

    type(cism_t), intent(inout) :: cism
    real(dp), dimension(:,:), intent(in), optional :: topg   ! bed topography (m), (nx, ny)
    real(dp),                 intent(in), optional :: eus    ! sea level (m)

    call check_active(cism, 'cism_set_bed')

    if (present(topg)) &
         call glissade_global_to_local(topg, cism%model%geometry%topg, cism%model%parallel, 'topg')
    if (present(eus)) cism%model%climate%eus = eus
    call glissade_update_topg_derived(cism%model)

  end subroutine cism_set_bed

!=======================================================================

  subroutine cism_run(cism, t_end)

    ! Advance the instance to t_end (yr) with glissade_tstep, one CISM time step (tinc) at a
    !  time, as cism_driver does; t_end - time must be a whole number of time steps.
    ! Accumulates the applied mass fluxes for cism_get_fluxes. Writes no output file.

    type(cism_t), intent(inout) :: cism
    real(dp),     intent(in)    :: t_end

    character(len=msg_length) :: message
    integer  :: n, k
    real(dp) :: time

    call check_active(cism, 'cism_run')

    n = nint((t_end - cism%time) / cism%tinc)
    if (n < 0 .or. abs(n*cism%tinc - (t_end - cism%time)) > 1.d-6*cism%tinc) then
       write(message,*) 'cism_run: t_end - time =', t_end - cism%time, &
            ' yr is not a whole number of time steps of', cism%tinc, ' yr'
       call write_log(message, GM_FATAL)
    endif

    call reset_sums(cism)
    cism%thck_start = cism%model%geometry%thck

    associate(model => cism%model)

    time = cism%time
    do k = 1, n
       call glissade_read_forcing(model, model)
       call glissade_retrieve_forcing(model, model)
       time = time + model%time%tinc
       model%time%time = time
       call glissade_tstep(model, time)
       call glissade_write_diagnostics(model, time, tstep_count = model%time%tstep_count)
       model%time%time = time

       cism%sum_smb     = cism%sum_smb     + model%climate%acab_applied * model%time%dt
       cism%sum_bmb     = cism%sum_bmb     + model%basal_melt%bmlt_applied * model%time%dt
       cism%sum_calving = cism%sum_calving + model%calving%calving_thck
       cism%sum_removal = cism%sum_removal + model%removal%removal_thck
       if (associated(model%lateral_melt%latmelt_thck)) &
            cism%sum_latmelt = cism%sum_latmelt + model%lateral_melt%latmelt_thck
    enddo

    end associate

    cism%run_time = n * cism%tinc
    cism%time = time

  end subroutine cism_run

!=======================================================================

  subroutine cism_diagnose(cism)

    ! The diagnostic solve (velocity, surface, masks) on the current state, for a state the
    !  host has changed outside cism_run (cism_set_bed before the first step, a restart).

    type(cism_t), intent(inout) :: cism

    call check_active(cism, 'cism_diagnose')
    call glissade_diagnostic_variable_solve(cism%model)

  end subroutine cism_diagnose

!=======================================================================

  subroutine cism_get_state(cism, thck, usrf, lsrf, topg, f_ground)

    ! The current state, global arrays (nx, ny) on main_task.

    type(cism_t), intent(inout) :: cism
    real(dp), dimension(:,:), intent(inout), optional :: &
         thck,      & ! ice thickness (m)
         usrf,      & ! upper surface elevation (m)
         lsrf,      & ! lower surface elevation (m)
         topg,      & ! bed topography (m)
         f_ground     ! grounded fraction of the cell (0-1)

    call check_active(cism, 'cism_get_state')

    if (present(thck))     call gather(cism, cism%model%geometry%thck, thck)
    if (present(usrf))     call gather(cism, cism%model%geometry%usrf, usrf)
    if (present(lsrf))     call gather(cism, cism%model%geometry%lsrf, lsrf)
    if (present(topg))     call gather(cism, cism%model%geometry%topg, topg)
    if (present(f_ground)) call gather(cism, cism%model%grounding_line%f_ground_cell, f_ground)

  end subroutine cism_get_state

!=======================================================================

  subroutine cism_get_fluxes(cism, dthck_dt, smb, bmb, calving, removal, latmelt)

    ! Means over the last cism_run (m/yr ice; the sums are in m, f is per yr), global
    !  arrays (nx, ny) on main_task; zero
    !  before the first. smb and bmb are the rates applied to the ice (bmb positive for
    !  melt), calving, removal (ice caps, tiny ice) and lateral melt the thickness lost.
    ! Their balance, smb - bmb - calving - removal - latmelt, differs from dthck_dt by
    !  what CISM removes or adds otherwise (e.g. thickness limits, inversion).

    type(cism_t), intent(inout) :: cism
    real(dp), dimension(:,:), intent(inout), optional :: dthck_dt, smb, bmb, calving, removal, latmelt

    real(dp) :: f

    call check_active(cism, 'cism_get_fluxes')

    f = 0.d0
    if (cism%run_time > 0.d0) f = 1.d0 / cism%run_time

    if (present(dthck_dt)) call gather(cism, (cism%model%geometry%thck - cism%thck_start)*f, dthck_dt)
    if (present(smb))      call gather(cism, cism%sum_smb*f, smb)
    if (present(bmb))      call gather(cism, cism%sum_bmb*f, bmb)
    if (present(calving))  call gather(cism, cism%sum_calving*f, calving)
    if (present(removal))  call gather(cism, cism%sum_removal*f, removal)
    if (present(latmelt))  call gather(cism, cism%sum_latmelt*f, latmelt)

  end subroutine cism_get_fluxes

!=======================================================================

  subroutine cism_write_output(cism, force)

    ! CISM's own output files ([CF output] of the config): each writes when its frequency
    !  is due, as in cism_driver, or now if force.

    type(cism_t), intent(inout) :: cism
    logical,      intent(in), optional :: force

    logical :: f

    call check_active(cism, 'cism_write_output')
    f = .false.
    if (present(force)) f = force
    call glissade_io_writeall(cism%model, cism%model, atend=f, time=cism%time)

  end subroutine cism_write_output

!=======================================================================

  subroutine cism_write_restart(cism, file)

    ! A CISM restart file of the current state ('restart' variables), from which cism_init
    !  (restart_file) continues the run exactly.

    type(cism_t),     intent(inout) :: cism
    character(len=*), intent(in)    :: file

    type(glimmer_nc_output), pointer :: oc

    call check_active(cism, 'cism_write_restart')

    allocate(oc)
    oc%nc%filename  = trim(file)
    oc%nc%vars      = ' restart '
    oc%nc%vars_copy = oc%nc%vars
    oc%freq         = cism%tinc

    call glimmer_nc_createfile(oc, cism%model%funits, cism%model%projection)
    call glimmer_nc_checkwrite_init(oc, cism%time, tstep_count = cism%model%time%tstep_count)
    call glissade_io_createall(cism%model, cism%model, outfiles=oc)
    call glissade_nc_fillall(cism%model, outfiles=oc)            ! coordinates
    call glissade_io_writeall(cism%model, cism%model, atend=.true., outfiles=oc, time=cism%time)
    call closeall_out(cism%model%funits, outfiles=oc)

  end subroutine cism_write_restart

!=======================================================================

  subroutine cism_end(cism)

    ! End the instance: CISM's output files close without a write (the host writes its records
    !  with cism_write_output), then glissade_finalise. The instance can be started again with
    !  cism_init (for example from a restart file), which appends to the same output files.

    type(cism_t), intent(inout) :: cism

    call check_active(cism, 'cism_end')
    call closeall_out(cism%model%funits)       ! else glissade_finalise writes the records still due
    call glissade_finalise(cism%model)
    deallocate(cism%model)
    deallocate(cism%thck_start, cism%sum_smb, cism%sum_bmb, cism%sum_calving, cism%sum_removal, &
               cism%sum_latmelt)
    cism%active = .false.

  end subroutine cism_end

!=======================================================================
! Helpers
!=======================================================================

  subroutine check_active(cism, proc)
    type(cism_t),     intent(in) :: cism
    character(len=*), intent(in) :: proc
    if (.not. cism%active) call write_log(proc//': the instance is not initialised (cism_init)', GM_FATAL)
  end subroutine check_active

  subroutine check_unused(config)

    ! Fatal if a section or key of the config was not read (CheckSections has logged each one).

    type(ConfigSection), pointer :: config

    type(ConfigSection), pointer :: cf
    type(ConfigValue),   pointer :: val
    integer :: n
    character(len=16) :: str_n

    n = 0
    cf => config
    do while (associated(cf))
       if (.not. cf%used) then
          n = n + 1
       else
          val => cf%values
          do while (associated(val))
             if (.not. val%used) n = n + 1
             val => val%next
          enddo
       endif
       cf => cf%next
    enddo
    if (n > 0) then
       write(str_n, '(i0)') n
       call write_log('cism_init (strict): '//trim(str_n)//' section(s) or key(s) of the config not read '// &
                      'by the code; see the warnings above', GM_FATAL)
    endif

  end subroutine check_unused

  subroutine reset_sums(cism)
    type(cism_t), intent(inout) :: cism
    cism%sum_smb = 0.d0
    cism%sum_bmb = 0.d0
    cism%sum_calving = 0.d0
    cism%sum_removal = 0.d0
    cism%sum_latmelt = 0.d0
    cism%run_time = 0.d0
  end subroutine reset_sums

  integer function free_unit()
    ! A unit number not connected to a file.
    logical :: opened
    do free_unit = 100, 999
       inquire(unit=free_unit, opened=opened)
       if (.not. opened) return
    enddo
    call write_log('cism_api: no free unit for the log file', GM_FATAL)
  end function free_unit

  subroutine gather(cism, local, global)
    ! A local field with halo cells into a global array (nx, ny) on main_task.
    type(cism_t),             intent(in)    :: cism
    real(dp), dimension(:,:), intent(in)    :: local
    real(dp), dimension(:,:), intent(inout) :: global
    real(dp), dimension(:,:), allocatable   :: g
    call gather_var(local, g, cism%model%parallel)
    if (main_task) then
       if (any(shape(global) /= [cism%nx, cism%ny])) &
            call write_log('cism_api: an output array is not of shape (nx, ny)', GM_FATAL)
       global = g
    endif
  end subroutine gather

end module cism_api
