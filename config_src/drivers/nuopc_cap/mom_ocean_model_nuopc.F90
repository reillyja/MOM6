! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Top-level module for the MOM6 ocean model in coupled mode.
module MOM_ocean_model_nuopc

! This is the top level module for the MOM6 ocean model.  It contains routines
! for initialization, termination and update of ocean model state.  This
! particular version wraps all of the calls for MOM6 in the calls that had
! been used for MOM4.
!
! This code is a stop-gap wrapper of the MOM6 code to enable it to be called
! in the same way as MOM4.

use MOM,                     only : initialize_MOM, step_MOM, MOM_control_struct, MOM_end
use MOM,                     only : extract_surface_state, allocate_surface_state, finish_MOM_initialization
use MOM,                     only : get_MOM_state_elements, MOM_state_is_synchronized
use MOM,                     only : get_ocean_stocks, step_offline
use MOM,                     only : save_MOM_restart
use MOM_state_initialization, only : pressure_displacement_reference
use MOM_coms,                only : field_chksum
use MOM_constants,           only : CELSIUS_KELVIN_OFFSET, hlf
use MOM_diag_mediator,       only : diag_ctrl, enable_averages, disable_averaging
use MOM_diag_mediator,       only : diag_mediator_close_registration, diag_mediator_end
use MOM_domains,             only : MOM_domain_type, domain2d, clone_MOM_domain, get_domain_extent
use MOM_domains,             only : pass_var, pass_vector, AGRID, BGRID_NE, CGRID_NE
use MOM_domains,             only : TO_ALL, Omit_Corners
use MOM_error_handler,       only : MOM_error, FATAL, WARNING, is_root_pe, MOM_mesg
use MOM_error_handler,       only : callTree_enter, callTree_leave
use MOM_file_parser,         only : get_param, log_version, close_param_file, param_file_type
use MOM_forcing_type,        only : allocate_forcing_type
use MOM_forcing_type,        only : forcing, mech_forcing
use MOM_forcing_type,        only : forcing_accumulate, copy_common_forcing_fields
use MOM_forcing_type,        only : copy_back_forcing_fields, set_net_mass_forcing
use MOM_forcing_type,        only : set_derived_forcing_fields
use MOM_forcing_type,        only : forcing_diagnostics, mech_forcing_diags
use MOM_get_input,           only : Get_MOM_Input, directories
use MOM_grid,                only : ocean_grid_type
use MOM_io,                  only : close_file, file_exists, read_data, write_version_number
use MOM_io,                  only : MOM_read_data
use MOM_marine_ice,          only : iceberg_forces, iceberg_fluxes, marine_ice_init, marine_ice_CS
use MOM_string_functions,    only : uppercase
use MOM_time_manager,        only : time_type, get_time, set_time, operator(>)
use MOM_time_manager,        only : operator(+), operator(-), operator(*), operator(/)
use MOM_time_manager,        only : operator(/=), operator(<=), operator(>=)
use MOM_time_manager,        only : operator(<), real_to_time_type, time_type_to_real
use MOM_interpolate,         only : time_interp_external_init
use MOM_tracer_flow_control, only : tracer_flow_control_CS, call_tracer_flux_init, call_tracer_set_forcing
use MOM_unit_scaling,        only : unit_scale_type
use MOM_variables,           only : surface
use MOM_verticalGrid,        only : verticalGrid_type
use MOM_ice_shelf,           only : initialize_ice_shelf, shelf_calc_flux, ice_shelf_CS
use MOM_ice_shelf,           only : add_shelf_forces, ice_shelf_end, ice_shelf_save_restart
use MOM_ice_shelf,           only : initialize_ice_shelf_fluxes, initialize_ice_shelf_forces
use MOM_ice_shelf,           only : adjust_ice_sheet_frazil
use MOM_ice_shelf,           only : ice_shelf_query
use MOM_ice_shelf,           only : update_coupled_shelf_load
use MOM_ice_shelf,           only : query_ice_shelf_thermodynamic_forcing
use MOM_ice_shelf,           only : set_sensitivity_exchange_support
use MOM_ice_shelf,           only : ice_shelf_compensation_audit_enabled
use MOM_ice_shelf,           only : apply_incremental_compensation
use MOM_ice_shelf,           only : linear_shelf_load_enabled, prepare_linear_shelf_load
use MOM_ice_shelf,           only : linear_shelf_diagnostic_fluxes
use MOM_ice_shelf,           only : shelf_thermal_enabled, shelf_thermal_interval
use MOM_ice_shelf,           only : capture_shelf_external_fluxes, begin_shelf_thermal_exchange
use MOM,                     only : prepare_coupled_shelf_thermal
use MOM_spatial_means,       only : global_area_integral
use MOM_data_override,       only : data_override_init
use MOM_coupler_types,       only : coupler_1d_bc_type, coupler_2d_bc_type
use MOM_coupler_types,       only : coupler_type_spawn, coupler_type_write_chksums
use MOM_coupler_types,       only : coupler_type_initialized, coupler_type_copy_data
use MOM_coupler_types,       only : coupler_type_set_diags, coupler_type_send_data
use MOM_io,                  only : stdout
use MOM_EOS,                 only : gsw_sp_from_sr, gsw_pt_from_ct
use MOM_wave_interface,      only : wave_parameters_CS, MOM_wave_interface_init
use MOM_wave_interface,      only : Update_Surface_Waves, query_wave_properties
use MOM_surface_forcing_nuopc, only : surface_forcing_init, convert_IOB_to_fluxes
use MOM_surface_forcing_nuopc, only : convert_IOB_to_forces, ice_ocn_bnd_type_chksum
use MOM_surface_forcing_nuopc, only : ice_ocean_boundary_type, surface_forcing_CS
use MOM_surface_forcing_nuopc, only : forcing_save_restart
use get_stochy_pattern_mod,  only : write_stoch_restart_ocn
use iso_fortran_env,           only : int64, real64
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

#include <MOM_memory.h>

#ifdef _USE_GENERIC_TRACER
use MOM_generic_tracer, only : MOM_generic_tracer_fluxes_accumulate
#endif

implicit none ; private

public ocean_model_init, ocean_model_end, update_ocean_model
public ocean_model_save_restart, Ocean_stock_pe
public ice_ocean_boundary_type
public ocean_model_init_sfc, ocean_model_flux_init
public ocean_model_restart
public ice_ocn_bnd_type_chksum
public ocean_public_type_chksum
public get_ocean_grid, query_ocean_state
public update_ice_shelf_load_from_glc
public query_icesheet_basal_melt_rate, query_icesheet_thermodynamic_forcing
public get_eps_omesh

!> This type is used for communication with other components via the FMS coupler.
!! The element names and types can be changed only with great deliberation, hence
!! the persistnce of things like the cutsy element name "avg_kount".
type, public ::  ocean_public_type
  type(domain2d) :: Domain    !< The domain for the surface fields.
  logical :: is_ocean_pe      !< .true. on processors that run the ocean model.
  character(len=32) :: instance_name = '' !< A name that can be used to identify
                                 !! this instance of an ocean model, for example
                                 !! in ensembles when writing messages.
  integer, pointer, dimension(:) :: pelist => NULL()   !< The list of ocean PEs.
  logical, pointer, dimension(:,:) :: maskmap =>NULL() !< A pointer to an array
                    !! indicating which logical processors are actually used for
                    !! the ocean code. The other logical processors would be all
                    !! land points and are not assigned to actual processors.
                    !! This need not be assigned if all logical processors are used.

  integer :: stagger = -999   !< The staggering relative to the tracer points
                    !! points of the two velocity components. Valid entries
                    !! include AGRID, BGRID_NE, CGRID_NE, BGRID_SW, and CGRID_SW,
                    !! corresponding to the community-standard Arakawa notation.
                    !! (These are named integers taken from the MOM_domains module.)
                    !! Following MOM5, stagger is BGRID_NE by default when the
                    !! ocean is initialized, but here it is set to -999 so that
                    !! a global max across ocean and non-ocean processors can be
                    !! used to determine its value.
  real, pointer, dimension(:,:)  :: &
    t_surf => NULL(),  & !< SST on t-cell (degrees Kelvin)
    s_surf => NULL(),  & !< SSS on t-cell (psu)
    u_surf => NULL(),  & !< i-velocity at the locations indicated by stagger, m/s.
    v_surf => NULL(),  & !< j-velocity at the locations indicated by stagger, m/s.
    sea_lev => NULL(), & !< Sea level in m after correction for surface pressure,
                         !! i.e. dzt(1) + eta_t + patm/rho0/grav (m)
    frazil =>NULL(),   &  !< Accumulated heating (in Joules/m^2) from frazil
                          !! formation in the ocean.
    melt_potential => NULL(), & !< Instantaneous heat used to melt sea ice (in J/m^2)
    area => NULL(),    &  !< cell area of the ocean surface, in m2.
    OBLD => NULL(),    &  !< Ocean boundary layer depth, in m.
    fco2_ocn => NULL()    !< Ocean CO2 flux, in kg CO2/m^2/s
  type(coupler_2d_bc_type) :: fields    !< A structure that may contain named
                                        !! arrays of tracer-related surface fields.
  integer                  :: avg_kount !< A count of contributions to running
                                        !! sums, used externally by the FMS coupler
                                        !! for accumulating averages of this type.
  integer, dimension(2)    :: axes = 0  !< Axis numbers that are available
                                        !! for I/O using this surface data.
end type ocean_public_type


!> The ocean_state_type contains all information about the state of the ocean,
!! with a format that is private so it can be readily changed without disrupting
!! other coupled components.
type, public :: ocean_state_type
  ! This type is private, and can therefore vary between different ocean models.
  logical :: is_ocean_PE = .false.  !< True if this is an ocean PE.
  type(time_type) :: Time     !< The ocean model's time and master clock.
  integer :: Restart_control  !< An integer that is bit-tested to determine whether
                              !! incremental restart files are saved and whether they
                              !! have a time stamped name.  +1 (bit 0) for generic
                              !! files and +2 (bit 1) for time-stamped files.  A
                              !! restart file is saved at the end of a run segment
                              !! unless Restart_control is negative.

  character(len=512) :: prescribed_shelf_prefix = "" !< Diagnostic replay only; empty keeps live coupling.
  real :: prescribed_shelf_origin_s = 0.0 !< Original experiment clock in seconds.
  real :: prescribed_shelf_interval_s = 432000.0 !< Archived geometry interval in seconds.
  integer :: nstep = 0        !< The number of calls to update_ocean.
  logical :: use_ice_shelf    !< If true, the ice shelf model is enabled.
  logical,public :: use_waves !< If true use wave coupling.
  character(len=40) :: wave_method !< Wave coupling method.
  logical,public :: use_MARBL !< If true, use MARBL tracers.

  logical :: icebergs_alter_ocean !< If true, the icebergs can change ocean the
                              !! ocean dynamics and forcing fluxes.
  logical :: restore_salinity !< If true, the coupled MOM driver adds a term to
                              !! restore salinity to a specified value.
  logical :: restore_temp     !< If true, the coupled MOM driver adds a term to
                              !! restore sst to a specified value.
  real :: press_to_z          !< A conversion factor between pressure and ocean
                              !! depth in m, usually 1/(rho_0*g), in m Pa-1.
  real :: C_p                 !< The heat capacity of seawater, in J K-1 kg-1.
  logical :: offline_tracer_mode = .false. !< If false, use the model in prognostic mode
                              !! with the barotropic and baroclinic dynamics, thermodynamics,
                              !! etc. stepped forward integrated in time.
                              !! If true, all of the above are bypassed with all
                              !! fields necessary to integrate only the tracer advection
                              !! and diffusion equation read in from files stored from
                              !! a previous integration of the prognostic model.

  logical :: single_step_call !< If true, advance the state of MOM with a single
                              !! step including both dynamics and thermodynamics.
                              !! If false, the two phases are advanced with
                              !! separate calls. The default is true.
  ! The following 3 variables are only used here if single_step_call is false.
  real    :: dt               !< (baroclinic) dynamics time step (seconds)
  real    :: dt_therm         !< thermodynamics time step [T ~> s]
  logical :: thermo_spans_coupling !< If true, thermodynamic and tracer time
                              !! steps can span multiple coupled time steps.
  logical :: diabatic_first   !< If true, apply diabatic and thermodynamic
                              !! processes before time stepping the dynamics.
  logical :: do_sppt         !< If true, stochastically perturb the diabatic and
                             !! write restarts
  logical :: pert_epbl       !< If true, then randomly perturb the KE dissipation and
                             !! genration termsand write restarts

  real :: eps_omesh           !< Max allowable difference between ESMF mesh and MOM6
                              !! domain coordinates

  type(directories) :: dirs   !< A structure containing several relevant directory paths.
  type(mech_forcing) :: forces !< A structure with the driving mechanical surface forces
  type(forcing)   :: fluxes   !< A structure containing pointers to
                              !! the thermodynamic ocean forcing fields.
  type(forcing)   :: flux_tmp !< A secondary structure containing pointers to the
                              !! ocean forcing fields for when multiple coupled
                              !! timesteps are taken per thermodynamic step.
  type(surface)   :: sfc_state !< A structure containing pointers to
                              !! the ocean surface state fields.
  type(ocean_grid_type), pointer :: &
    grid => NULL()            !< A pointer to a grid structure containing metrics
                              !! and related information.
  type(verticalGrid_type), pointer :: &
    GV => NULL()              !< A pointer to a structure containing information
                              !! about the vertical grid.
  type(unit_scale_type), pointer :: US => NULL() !< A pointer to a structure containing
                              !! dimensional unit scaling factors.
  type(MOM_control_struct)    :: MOM_CSp
                              !< MOM control structure
  type(ice_shelf_CS), pointer :: &
    Ice_shelf_CSp => NULL()   !< A pointer to the control structure for the
                              !! ice shelf model that couples with MOM6.  This
                              !! is null if there is no ice shelf.
  logical         :: override_melt !< If true, override melt using data_override
  type(marine_ice_CS), pointer :: &
    marine_ice_CSp => NULL()  !< A pointer to the control structure for the
                              !! marine ice effects module.
  type(tracer_flow_control_CS), pointer :: &
    tracer_flow_CSp => NULL()  !< A pointer to the tracer flow control structure
  type(wave_parameters_CS), pointer, public :: &
    Waves => NULL()           !< A pointer to the surface wave control structure
  type(surface_forcing_CS), pointer :: &
    forcing_CSp => NULL()     !< A pointer to the MOM forcing control structure
  type(diag_ctrl), pointer :: &
    diag => NULL()            !< A pointer to the diagnostic regulatory structure
end type ocean_state_type

contains

!> ocean_model_init initializes the ocean model, including registering fields
!! for restarts and reading restart files if appropriate.
!!
!!   This subroutine initializes both the ocean state and the ocean surface type.
!! Because of the way that indicies and domains are handled, Ocean_sfc must have
!! been used in a previous call to initialize_ocean_type.
subroutine ocean_model_init(Ocean_sfc, OS, Time_init, Time_in, gas_fields_ocn, input_restart_file, inst_index)
  type(ocean_public_type), target, &
                       intent(inout) :: Ocean_sfc !< A structure containing various publicly
                                !! visible ocean surface properties after initialization,
                                !! the data in this type is intent out.
  type(ocean_state_type), pointer    :: OS        !< A structure whose internal
                                !! contents are private to ocean_model_mod that may be used to
                                !! contain all information about the ocean's interior state.
  type(time_type),     intent(in)    :: Time_init !< The start time for the coupled model's calendar
  type(time_type),     intent(in)    :: Time_in   !< The time at which to initialize the ocean model.
  type(coupler_1d_bc_type), &
             optional, intent(in)    :: gas_fields_ocn !< If present, this type describes the
                                              !! ocean and surface-ice fields that will participate
                                              !! in the calculation of additional gas or other
                                              !! tracer fluxes, and can be used to spawn related
                                              !! internal variables in the ice model.
  character(len=*), optional, intent(in) :: input_restart_file !< If present, name of restart file to read
  integer, optional :: inst_index !< Ensemble index provided by the cap (instead of FMS ensemble manager)

  ! Local variables
  type(pressure_displacement_reference), pointer :: compensation_ref => NULL()
  real :: Rho0        ! The Boussinesq ocean density, in kg m-3.
  real :: G_Earth     ! The gravitational acceleration in m s-2.
  real :: HFrz        !< If HFrz > 0 (m), melt potential will be computed.
                      !! The actual depth over which melt potential is computed will
                      !! min(HFrz, OBLD), where OBLD is the boundary layer depth.
                      !! If HFrz <= 0 (default), melt potential will not be computed.
  logical :: use_melt_pot !< If true, allocate melt_potential array


! This include declares and sets the variable "version".
#include "version_variable.h"
  character(len=40)  :: mdl = "ocean_model_init"  ! This module's name.
  character(len=48)  :: stagger
  integer :: secs, days
  type(param_file_type) :: param_file !< A structure to parse for run-time parameters
  logical :: use_temperature

  call callTree_enter("ocean_model_init(), ocean_model_MOM.F90")
  if (associated(OS)) then
    call MOM_error(WARNING, "ocean_model_init called with an associated "// &
                   "ocean_state_type structure. Model is already initialized.")
    return
  endif
  allocate(OS)

  OS%is_ocean_pe = Ocean_sfc%is_ocean_pe
  if (.not.OS%is_ocean_pe) return

  call time_interp_external_init

  OS%Time = Time_in
  call initialize_MOM(OS%Time, Time_init, param_file, OS%dirs, OS%MOM_CSp, &
                      Time_in, offline_tracer_mode=OS%offline_tracer_mode, &
                      input_restart_file=input_restart_file, &
                      diag_ptr=OS%diag, count_calls=.true., tracer_flow_CSp=OS%tracer_flow_CSp, &
                      waves_CSp=OS%Waves, ensemble_num=inst_index, &
                      displacement_reference=compensation_ref)
  call get_MOM_state_elements(OS%MOM_CSp, G=OS%grid, GV=OS%GV, US=OS%US, C_p=OS%C_p, &
                              C_p_scaled=OS%fluxes%C_p, use_temp=use_temperature)

  ! Read all relevant parameters and write them to the model log.
  call log_version(param_file, mdl, version, "")

  call get_param(param_file, mdl, "SINGLE_STEPPING_CALL", OS%single_step_call, &
                 "If true, advance the state of MOM with a single step "//&
                 "including both dynamics and thermodynamics.  If false, "//&
                 "the two phases are advanced with separate calls.", default=.true.)
  call get_param(param_file, mdl, "DT", OS%dt, &
                 "The (baroclinic) dynamics time step.  The time-step that is actually "//&
                 "used will be an integer fraction of the forcing time-step.", &
                 units="s", scale=OS%US%s_to_T, fail_if_missing=.true.)
  call get_param(param_file, mdl, "DT_THERM", OS%dt_therm, &
                 "The thermodynamic and tracer advection time step. "//&
                 "Ideally DT_THERM should be an integer multiple of DT "//&
                 "and less than the forcing or coupling time-step, unless "//&
                 "THERMO_SPANS_COUPLING is true, in which case DT_THERM "//&
                 "can be an integer multiple of the coupling timestep.  By "//&
                 "default DT_THERM is set to DT.", &
                 units="s", default=OS%US%T_to_s*OS%dt, scale=OS%US%s_to_T)
  call get_param(param_file, "MOM", "THERMO_SPANS_COUPLING", OS%thermo_spans_coupling, &
                 "If true, the MOM will take thermodynamic and tracer "//&
                 "timesteps that can be longer than the coupling timestep. "//&
                 "The actual thermodynamic timestep that is used in this "//&
                 "case is the largest integer multiple of the coupling "//&
                 "timestep that is less than or equal to DT_THERM.", default=.false.)
  call get_param(param_file, mdl, "DIABATIC_FIRST", OS%diabatic_first, &
                 "If true, apply diabatic and thermodynamic processes, "//&
                 "including buoyancy forcing and mass gain or loss, "//&
                 "before stepping the dynamics forward.", default=.false.)

  call get_param(param_file, mdl, "RESTART_CONTROL", OS%Restart_control, &
                 "An integer whose bits encode which restart files are "//&
                 "written. Add 2 (bit 1) for a time-stamped file, and odd "//&
                 "(bit 0) for a non-time-stamped file.  A restart file "//&
                 "will be saved at the end of the run segment for any "//&
                 "non-negative value.", default=1)
  call get_param(param_file, mdl, "OCEAN_SURFACE_STAGGER", stagger, &
                 "A case-insensitive character string to indicate the "//&
                 "staggering of the surface velocity field that is "//&
                 "returned to the coupler.  Valid values include "//&
                 "'A', 'B', or 'C'.", default="C")
  if (uppercase(stagger(1:1)) == 'A') then ; Ocean_sfc%stagger = AGRID
  elseif (uppercase(stagger(1:1)) == 'B') then ; Ocean_sfc%stagger = BGRID_NE
  elseif (uppercase(stagger(1:1)) == 'C') then ; Ocean_sfc%stagger = CGRID_NE
  else ; call MOM_error(FATAL,"ocean_model_init: OCEAN_SURFACE_STAGGER = "// &
                        trim(stagger)//" is invalid.") ; endif

  call get_param(param_file, mdl, "EPS_OMESH",OS%eps_omesh, &
                 "Maximum allowable difference between ESMF mesh and "//&
                 "MOM6 domain coordinates in nuopc cap.", &
                 units="degrees", default=1.e-4)
  call get_param(param_file, mdl, "RESTORE_SALINITY",OS%restore_salinity, &
                 "If true, the coupled driver will add a globally-balanced "//&
                 "fresh-water flux that drives sea-surface salinity "//&
                 "toward specified values.", default=.false.)
  call get_param(param_file, mdl, "RESTORE_TEMPERATURE",OS%restore_temp, &
                 "If true, the coupled driver will add a "//&
                 "heat flux that drives sea-surface temperature "//&
                 "toward specified values.", default=.false.)
  call get_param(param_file, mdl, "RHO_0", Rho0, &
                 "The mean ocean density used with BOUSSINESQ true to "//&
                 "calculate accelerations and the mass for conservation "//&
                 "properties, or with BOUSSINESQ false to convert some "//&
                 "parameters from vertical units of m to kg m-2.", &
                 units="kg m-3", default=1035.0)
  call get_param(param_file, mdl, "G_EARTH", G_Earth, &
                 "The gravitational acceleration of the Earth.", &
                 units="m s-2", default = 9.80)

  call get_param(param_file, mdl, "PRESCRIBED_SHELF_DIAGNOSTIC_PREFIX", OS%prescribed_shelf_prefix, &
      "Nonempty selects archived geometry for ocean-response diagnostics only; empty retains evolving coupling.", &
      default="", do_not_log=.true.)
  call get_param(param_file, mdl, "PRESCRIBED_SHELF_DIAGNOSTIC_INTERVAL", OS%prescribed_shelf_interval_s, &
      "Interval of the archived diagnostic shelf sequence.", units="s", default=432000.0, do_not_log=.true.)
  OS%prescribed_shelf_origin_s = time_type_to_real(Time_init)
  call get_param(param_file, mdl, "ICE_SHELF",  OS%use_ice_shelf, &
                 "If true, enables the ice shelf model.", default=.false.)

  call get_param(param_file, mdl, "ICEBERGS_APPLY_RIGID_BOUNDARY",  OS%icebergs_alter_ocean, &
                 "If true, allows icebergs to change boundary condition felt by ocean", default=.false.)

  OS%press_to_z = 1.0/(Rho0*G_Earth)

  call get_param(param_file, mdl, "HFREEZE", HFrz, &
                 "If HFREEZE > 0, melt potential will be computed. The actual depth "//&
                 "over which melt potential is computed will be min(HFREEZE, OBLD), "//&
                 "where OBLD is the boundary layer depth. If HFREEZE <= 0 (default), "//&
                 "melt potential will not be computed.", units="m", default=-1.0, do_not_log=.true.)

  if (HFrz .gt. 0.0) then
    use_melt_pot=.true.
  else
    use_melt_pot=.false.
  endif

  call get_param(param_file, mdl, "USE_WAVES", OS%Use_Waves, &
       "If true, enables surface wave modules.", default=.false.)
  call get_param(param_file, mdl, "USE_MARBL_TRACERS", OS%use_MARBL, &
                 default=.false., do_not_log=.true.)

  !   Consider using a run-time flag to determine whether to do the diagnostic
  ! vertical integrals, since the related 3-d sums are not negligible in cost.
  call allocate_surface_state(OS%sfc_state, OS%grid, use_temperature, &
                              do_integrals=.true., gas_fields_ocn=gas_fields_ocn, &
                              use_meltpot=use_melt_pot, use_iceshelves=OS%use_ice_shelf, &
                              use_marbl_tracers=OS%use_MARBL)

  call surface_forcing_init(Time_in, OS%grid, OS%US, param_file, OS%diag, &
                            OS%forcing_CSp, OS%restore_salinity, OS%restore_temp, OS%use_waves)

  if (OS%use_ice_shelf)  then
    call initialize_ice_shelf(param_file, OS%grid, OS%Time, OS%ice_shelf_CSp, &
                              OS%diag, Time_init, OS%dirs%output_directory, &
                              reference_vertical_grid=OS%GV, displacement_reference=compensation_ref)
    call initialize_ice_shelf_fluxes(OS%ice_shelf_CSp, OS%grid, OS%US, OS%fluxes)
    call initialize_ice_shelf_fluxes(OS%ice_shelf_CSp, OS%grid, OS%US, OS%flux_tmp)
    call initialize_ice_shelf_forces(OS%ice_shelf_CSp, OS%grid, OS%US, OS%forces)
    call ice_shelf_query(OS%ice_shelf_CSp, OS%grid, data_override_melt=OS%override_melt)
    if (OS%override_melt) call data_override_init(Ocean_Domain_in=OS%grid%domain%mpp_domain)
  endif
  if (OS%icebergs_alter_ocean)  then
    call marine_ice_init(OS%Time, OS%grid, param_file, OS%diag, OS%marine_ice_CSp)
    if (.not. OS%use_ice_shelf) &
      call allocate_forcing_type(OS%grid, OS%fluxes, shelf=.true.)
  endif

  if (OS%Use_Waves) then
    call get_param(param_file, mdl, "WAVE_METHOD", OS%wave_method, default="EMPTY", do_not_log=.true.)
  endif
  call allocate_forcing_type(OS%grid, OS%fluxes, waves=.true., lamult=(trim(OS%wave_method)=="EFACTOR"))

  ! MOM_wave_interface_init is called regardless of the value of USE_WAVES because
  ! it also initializes statistical waves.
  call MOM_wave_interface_init(OS%Time, OS%grid, OS%GV, OS%US, param_file, OS%Waves, OS%diag)

  call initialize_ocean_public_type(OS%grid%Domain, Ocean_sfc, OS%diag, gas_fields_ocn=gas_fields_ocn)

  ! This call can only occur here if the coupler_bc_type variables have been
  ! initialized already using the information from gas_fields_ocn.
  if (present(gas_fields_ocn)) then
    call coupler_type_set_diags(Ocean_sfc%fields, "ocean_sfc", &
                                Ocean_sfc%axes(1:2), Time_in)

    call extract_surface_state(OS%MOM_CSp, OS%sfc_state)

    if (OS%use_ice_shelf .and. allocated(OS%sfc_state%frazil)) &
      call adjust_ice_sheet_frazil(OS%sfc_state, OS%fluxes, OS%Ice_shelf_CSp)

    call convert_state_to_ocean_type(OS%sfc_state, Ocean_sfc, OS%grid, OS%US)

  endif

  call extract_surface_state(OS%MOM_CSp, OS%sfc_state)

  if (OS%use_ice_shelf .and. allocated(OS%sfc_state%frazil)) &
    call adjust_ice_sheet_frazil(OS%sfc_state, OS%fluxes, OS%Ice_shelf_CSp)

! get number of processors and PE list for stocasthci physics initialization
  call get_param(param_file, mdl, "DO_SPPT", OS%do_sppt, &
                 "If true, then stochastically perturb the thermodynamic "//&
                 "tendencies of T,S, and h.  Amplitude and correlations are "//&
                 "controlled by the nam_stoch namelist in the UFS model only.", &
                 default=.false.)
  call get_param(param_file, mdl, "PERT_EPBL", OS%pert_epbl, &
                 "If true, then stochastically perturb the kinetic energy "//&
                 "production and dissipation terms.  Amplitude and correlations are "//&
                 "controlled by the nam_stoch namelist in the UFS model only.", &
                 default=.false.)

  call close_param_file(param_file)
  call diag_mediator_close_registration(OS%diag)

  if (is_root_pe()) &
    write(stdout,'(/12x,a/)') '======== COMPLETED MOM INITIALIZATION ========'

  call callTree_leave("ocean_model_init(")
end subroutine ocean_model_init

!> update_ocean_model uses the forcing in Ice_ocean_boundary to advance the
!! ocean model's state from the input value of Ocean_state (which must be for
!! time time_start_update) for a time interval of Ocean_coupling_time_step,
!! returning the publicly visible ocean surface properties in Ocean_sfc and
!! storing the new ocean properties in Ocean_state.
subroutine update_ocean_model(Ice_ocean_boundary, OS, Ocean_sfc, &
                              time_start_update, Ocean_coupling_time_step, &
                              cesm_coupled, update_dyn, update_thermo, Ocn_fluxes_used)
  type(ice_ocean_boundary_type), &
                     intent(in)    :: Ice_ocean_boundary !< A structure containing the
                                              !! various forcing fields coming from the ice.
  type(ocean_state_type), &
                     pointer       :: OS      !< A pointer to a private structure containing
                                              !! the internal ocean state.
  type(ocean_public_type), &
                     intent(inout) :: Ocean_sfc !< A structure containing all the
                                              !! publicly visible ocean surface fields after
                                              !! a coupling time step.  The data in this type is
                                              !! intent out.
  type(time_type),   intent(in)    :: time_start_update  !< The time at the beginning of the update step.
  type(time_type),   intent(in)    :: Ocean_coupling_time_step !< The amount of time over
                                              !! which to advance the ocean.
  logical,           intent(in)    :: cesm_coupled !< Flag to check if coupled with cesm
  logical, optional, intent(in)    :: update_dyn !< If present and false, do not do updates
                                              !! due to the ocean dynamics.
  logical, optional, intent(in)    :: update_thermo !< If present and false, do not do updates
                                              !! due to the ocean thermodynamics or remapping.
  logical, optional, intent(in)    :: Ocn_fluxes_used !< If present, this indicates whether the
                                              !! cumulative thermodynamic fluxes from the ocean,
                                              !! like frazil, have been used and should be reset.
  ! Local variables
  type(time_type) :: Master_time ! This allows step_MOM to temporarily change
                                 ! the time that is seen by internal modules.
  type(time_type) :: Time1       ! The value of the ocean model's time at the
                                 ! start of a call to step_MOM.
  integer :: index_bnds(4)       ! The computational domain index bounds in the
                                 ! ice-ocean boundary type.
  real :: weight          ! Flux accumulation weight
  real :: dt_coupling     ! The coupling time step in rescaled seconds [T ~> s].
  integer :: nts          ! The number of baroclinic dynamics time steps
                          ! within dt_coupling.
  real :: dt_therm        ! A limited and quantized version of OS%dt_therm [T ~> s]
  real :: dt_dyn          ! The dynamics time step [T ~> s]
  real :: dtdia           ! The diabatic time step [T ~> s]
  real :: t_elapsed_seg   ! The elapsed time in this update segment [T ~> s]
  real :: final_mass_kg_s, final_component_sum_kg_s !< Final ocean water-source rates [kg s-1].
  real :: final_lprec_kg_s, final_fprec_kg_s, final_vprec_kg_s !< Precipitation rates [kg s-1].
  real :: final_evap_kg_s, final_lrunoff_kg_s, final_frunoff_kg_s !< Evaporation/runoff rates [kg s-1].
  real :: final_lrunoff_glc_kg_s, final_frunoff_glc_kg_s !< Land-ice runoff rates [kg s-1].
  real :: final_seaice_melt_kg_s !< Sea-ice melt rate [kg s-1].
  integer :: n, n_max, n_last_thermo
  type(time_type) :: Time2  ! A temporary time.
  logical :: thermo_does_span_coupling ! If true, thermodynamic forcing spans
                                       ! multiple dynamic timesteps.
  logical :: do_dyn       ! If true, step the ocean dynamics and transport.
  logical :: do_thermo    ! If true, step the ocean thermodynamics.
  logical :: step_thermo           ! If true, take a thermodynamic step.
  integer :: secs, days
  integer :: is, ie, js, je

  call callTree_enter("update_ocean_model(), MOM_ocean_model_nuopc.F90")
  call get_time(Ocean_coupling_time_step, secs, days)
  dt_coupling = OS%US%s_to_T*(86400.0*real(days) + real(secs))

  if (time_start_update /= OS%Time) then
    call MOM_error(WARNING, "update_ocean_model: internal clock does not "//&
                            "agree with time_start_update argument.")
  endif
  if (.not.associated(OS)) then
    call MOM_error(FATAL, "update_ocean_model called with an unassociated "// &
                    "ocean_state_type structure. ocean_model_init must be "//  &
                    "called first to allocate this structure.")
    return
  endif

  do_dyn = .true. ; if (present(update_dyn)) do_dyn = update_dyn
  do_thermo = .true. ; if (present(update_thermo)) do_thermo = update_thermo
  ! This is benign but not necessary if ocean_model_init_sfc was called or if
  ! OS%sfc_state%tr_fields was spawned in ocean_model_init.  Consider removing it.
  is = OS%grid%isc ; ie = OS%grid%iec ; js = OS%grid%jsc ; je = OS%grid%jec
  call coupler_type_spawn(Ocean_sfc%fields, OS%sfc_state%tr_fields, &
                          (/is,is,ie,ie/), (/js,js,je,je/), as_needed=.true.)

  ! Translate Ice_ocean_boundary into fluxes.
  call get_domain_extent(Ocean_sfc%Domain, index_bnds(1), index_bnds(2), index_bnds(3), index_bnds(4))

  weight = 1.0

  call convert_IOB_to_forces(Ice_ocean_boundary, OS%forces, index_bnds, OS%Time, &
                             OS%grid, OS%US, OS%forcing_CSp)

  if (OS%fluxes%fluxes_used) then

    ! enable_averages() is necessary to post forcing fields to diagnostics
    call enable_averages(dt_coupling, OS%Time + Ocean_coupling_time_step, OS%diag)

    if (do_thermo) &
      call convert_IOB_to_fluxes(Ice_ocean_boundary, OS%fluxes, index_bnds, OS%Time, dt_coupling, &
                               OS%grid, OS%US, OS%forcing_CSp, OS%sfc_state, &
                               OS%restore_salinity, OS%restore_temp)

    ! Add ice shelf fluxes
    if (OS%use_ice_shelf) then
      if (do_thermo) then
        call capture_shelf_external_fluxes(OS%Ice_shelf_CSp, OS%grid, OS%fluxes)
        call prepare_coupled_shelf_thermal(OS%MOM_CSp, OS%Ice_shelf_CSp)
        call shelf_calc_flux(OS%sfc_state, OS%fluxes, OS%Time, &
            shelf_thermal_interval(OS%Ice_shelf_CSp, dt_coupling), OS%Ice_shelf_CSp)
      endif
      if (do_dyn) &
        call add_shelf_forces(OS%grid, OS%US, OS%Ice_shelf_CSp, OS%forces)
    endif
    if (OS%icebergs_alter_ocean)  then
      if (do_dyn) &
        call iceberg_forces(OS%grid, OS%forces, OS%use_ice_shelf, &
                            OS%sfc_state, dt_coupling, OS%marine_ice_CSp)
      if (do_thermo) &
        call iceberg_fluxes(OS%grid, OS%US, OS%fluxes, OS%use_ice_shelf, &
                          OS%sfc_state, dt_coupling, OS%marine_ice_CSp)
    endif

    ! Fields that exist in both the forcing and mech_forcing types must be copied.
    call copy_common_forcing_fields(OS%forces, OS%fluxes, OS%grid, skip_pres=.true.)

#ifdef _USE_GENERIC_TRACER
    call enable_averages(dt_coupling, OS%Time + Ocean_coupling_time_step, OS%diag) !Is this needed?
    call MOM_generic_tracer_fluxes_accumulate(OS%fluxes, weight) !here weight=1, just saving the current fluxes
#endif
  else
    if (shelf_thermal_enabled(OS%Ice_shelf_CSp)) &
      call MOM_error(FATAL, 'mom_ocean_model_nuopc: thermal probe needs direct forcing buffer')
    OS%flux_tmp%C_p = OS%fluxes%C_p
    if (do_thermo) &
      call convert_IOB_to_fluxes(Ice_ocean_boundary, OS%flux_tmp, index_bnds, OS%Time, dt_coupling, &
                               OS%grid, OS%US, OS%forcing_CSp, OS%sfc_state, OS%restore_salinity, OS%restore_temp)

    if (OS%use_ice_shelf) then
      if (do_thermo) &
        call shelf_calc_flux(OS%sfc_state, OS%flux_tmp, OS%Time, dt_coupling, OS%Ice_shelf_CSp)
      if (do_dyn) &
        call add_shelf_forces(OS%grid, OS%US, OS%Ice_shelf_CSp, OS%forces)
    endif
    if (OS%icebergs_alter_ocean)  then
      if (do_dyn) &
        call iceberg_forces(OS%grid, OS%forces, OS%use_ice_shelf, &
                            OS%sfc_state, dt_coupling, OS%marine_ice_CSp)
      if (do_thermo) &
        call iceberg_fluxes(OS%grid, OS%US, OS%flux_tmp, OS%use_ice_shelf, &
                          OS%sfc_state, dt_coupling, OS%marine_ice_CSp)
    endif

    call forcing_accumulate(OS%flux_tmp, OS%forces, OS%fluxes, OS%grid, weight)
    ! Some of the fields that exist in both the forcing and mech_forcing types
    ! (e.g., ustar) are time-averages must be copied back to the forces type.
    call copy_back_forcing_fields(OS%fluxes, OS%forces, OS%grid)

#ifdef _USE_GENERIC_TRACER
    call MOM_generic_tracer_fluxes_accumulate(OS%flux_tmp, weight) !weight of the current flux in the running average
#endif
  endif
  call set_derived_forcing_fields(OS%forces, OS%fluxes, OS%grid, OS%US, OS%GV%Rho0)
  call set_net_mass_forcing(OS%fluxes, OS%forces, OS%grid, OS%US)
  if (OS%use_ice_shelf) then
    if (linear_shelf_load_enabled(OS%Ice_shelf_CSp)) then
      if (.not.OS%single_step_call .or. .not.do_dyn .or. .not.do_thermo) &
        call MOM_error(FATAL, 'Linear shelf load requires synchronized SINGLE_STEPPING_CALL')
      call prepare_linear_shelf_load(OS%Ice_shelf_CSp, OS%grid, OS%US, &
          OS%forces, OS%fluxes, OS%Time, dt_coupling)
      call begin_shelf_thermal_exchange(OS%Ice_shelf_CSp, OS%grid, OS%US, OS%Time, dt_coupling)
    else
      if (do_thermo) call apply_incremental_compensation(OS%Ice_shelf_CSp, OS%grid, OS%GV, OS%US, &
          OS%forces, OS%fluxes, OS%Time, dt_coupling)
    endif

    if (ice_shelf_compensation_audit_enabled(OS%Ice_shelf_CSp) .and. &
        .not.linear_shelf_load_enabled(OS%Ice_shelf_CSp)) then
      if (.not. associated(OS%forces%net_mass_src)) &
        call MOM_error(FATAL, "mom_ocean_model_nuopc.F90, update_ocean_model: final net_mass_src is absent")
      final_mass_kg_s = global_area_integral(OS%forces%net_mass_src, OS%grid, &
                                            unscale=OS%US%RZ_T_to_kg_m2s)
      final_lprec_kg_s = 0.0 ; final_fprec_kg_s = 0.0 ; final_vprec_kg_s = 0.0
      final_evap_kg_s = 0.0 ; final_lrunoff_kg_s = 0.0 ; final_frunoff_kg_s = 0.0
      final_lrunoff_glc_kg_s = 0.0 ; final_frunoff_glc_kg_s = 0.0 ; final_seaice_melt_kg_s = 0.0
      if (associated(OS%fluxes%lprec)) &
        final_lprec_kg_s = global_area_integral(OS%fluxes%lprec, OS%grid, &
                                               unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%fprec)) &
        final_fprec_kg_s = global_area_integral(OS%fluxes%fprec, OS%grid, &
                                               unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%vprec)) &
        final_vprec_kg_s = global_area_integral(OS%fluxes%vprec, OS%grid, &
                                               unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%evap)) &
        final_evap_kg_s = global_area_integral(OS%fluxes%evap, OS%grid, &
                                              unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%lrunoff)) &
        final_lrunoff_kg_s = global_area_integral(OS%fluxes%lrunoff, OS%grid, &
                                                 unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%frunoff)) &
        final_frunoff_kg_s = global_area_integral(OS%fluxes%frunoff, OS%grid, &
                                                 unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%lrunoff_glc)) &
        final_lrunoff_glc_kg_s = global_area_integral(OS%fluxes%lrunoff_glc, OS%grid, &
                                                     unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%frunoff_glc)) &
        final_frunoff_glc_kg_s = global_area_integral(OS%fluxes%frunoff_glc, OS%grid, &
                                                     unscale=OS%US%RZ_T_to_kg_m2s)
      if (associated(OS%fluxes%seaice_melt)) &
        final_seaice_melt_kg_s = global_area_integral(OS%fluxes%seaice_melt, OS%grid, &
                                                     unscale=OS%US%RZ_T_to_kg_m2s)
      final_component_sum_kg_s = (((final_lprec_kg_s + final_fprec_kg_s) + final_vprec_kg_s) + &
                                  (final_evap_kg_s + final_seaice_melt_kg_s)) + &
                                 (((final_lrunoff_kg_s + final_frunoff_kg_s) + final_lrunoff_glc_kg_s) + &
                                  final_frunoff_glc_kg_s)
      if (is_root_pe()) then
        write(stdout,'(a,es23.15,a,es23.15,a,es15.7)') 'Y9FINAL net_mass_kg_s=', final_mass_kg_s, &
             ' component_sum_kg_s=', final_component_sum_kg_s, ' dt_s=', dt_coupling*OS%US%T_to_s
        write(stdout,'(a,es23.15,a,es23.15,a,es23.15)') 'Y9FINAL lprec_kg_s=', final_lprec_kg_s, &
             ' fprec_kg_s=', final_fprec_kg_s, ' vprec_kg_s=', final_vprec_kg_s
        write(stdout,'(a,es23.15,a,es23.15,a,es23.15)') 'Y9FINAL evap_kg_s=', final_evap_kg_s, &
             ' lrunoff_kg_s=', final_lrunoff_kg_s, ' frunoff_kg_s=', final_frunoff_kg_s
        write(stdout,'(a,es23.15,a,es23.15,a,es23.15)') 'Y9FINAL lrunoff_glc_kg_s=', final_lrunoff_glc_kg_s, &
             ' frunoff_glc_kg_s=', final_frunoff_glc_kg_s, ' seaice_melt_kg_s=', final_seaice_melt_kg_s
      endif
    endif
  endif

  if (OS%use_waves) then
    if (OS%wave_method /= "EFACTOR") then
      call Update_Surface_Waves(OS%grid, OS%GV, OS%US, OS%time, ocean_coupling_time_step, OS%waves, OS%forces)
    endif
  endif

  if (OS%nstep==0) then
    call finish_MOM_initialization(OS%Time, OS%dirs, OS%MOM_CSp)
  endif

  if (do_thermo) &
    call call_tracer_set_forcing(OS%sfc_state, OS%fluxes, OS%Time, &
                                 real_to_time_type(dt_coupling), OS%grid, OS%US, OS%GV%Rho0, &
                                 OS%tracer_flow_CSp)

  call disable_averaging(OS%diag)
  Master_time = OS%Time ; Time1 = OS%Time

  if (OS%offline_tracer_mode) then
    call step_offline(OS%forces, OS%fluxes, OS%sfc_state, Time1, dt_coupling, OS%MOM_CSp)
  elseif ((.not.do_thermo) .or. (.not.do_dyn)) then
    ! The call sequence is being orchestrated from outside of update_ocean_model.
    call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time1, dt_coupling, OS%MOM_CSp, &
                  Waves=OS%Waves, do_dynamics=do_thermo, do_thermodynamics=do_dyn, &
                  reset_therm=Ocn_fluxes_used)
 !### What to do with these?   , start_cycle=(n==1), end_cycle=.false., cycle_length=dt_coupling)

  elseif (OS%single_step_call) then
    if (linear_shelf_load_enabled(OS%Ice_shelf_CSp)) then
      call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time1, dt_coupling, OS%MOM_CSp, &
                    Waves=OS%Waves, coupled_shelf=OS%Ice_shelf_CSp)
    else
      call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time1, dt_coupling, OS%MOM_CSp, Waves=OS%Waves)
    endif
  else
    n_max = 1 ; if (dt_coupling > OS%dt) n_max = ceiling(dt_coupling/OS%dt - 0.001)
    dt_dyn = dt_coupling / real(n_max)
    thermo_does_span_coupling = (OS%thermo_spans_coupling .and. &
                                (OS%dt_therm > 1.5*dt_coupling))

    if (thermo_does_span_coupling) then
      dt_therm = dt_coupling * floor(OS%dt_therm / dt_coupling + 0.001)
      nts = floor(dt_therm/dt_dyn + 0.001)
    else
      nts = MAX(1,MIN(n_max,floor(OS%dt_therm/dt_dyn + 0.001)))
      n_last_thermo = 0
    endif

    Time2 = Time1 ; t_elapsed_seg = 0.0
    do n=1,n_max
      if (OS%diabatic_first) then
        if (thermo_does_span_coupling) call MOM_error(FATAL, &
            "MOM is not yet set up to have restarts that work with "//&
            "THERMO_SPANS_COUPLING and DIABATIC_FIRST.")
        if (modulo(n-1,nts)==0) then
          dtdia = dt_dyn*min(nts,n_max-(n-1))
          call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time2, dtdia, OS%MOM_CSp, &
                        Waves=OS%Waves, do_dynamics=.false., do_thermodynamics=.true., &
                        start_cycle=(n==1), end_cycle=.false., cycle_length=dt_coupling)
        endif

        call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time2, dt_dyn, OS%MOM_CSp, &
                      Waves=OS%Waves, do_dynamics=.true., do_thermodynamics=.false., &
                      start_cycle=.false., end_cycle=(n==n_max), cycle_length=dt_coupling)
      else
        call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time2, dt_dyn, OS%MOM_CSp, &
                      Waves=OS%Waves, do_dynamics=.true., do_thermodynamics=.false., &
                      start_cycle=(n==1), end_cycle=.false., cycle_length=dt_coupling)

        step_thermo = .false.
        if (thermo_does_span_coupling) then
          dtdia = dt_therm
          step_thermo = MOM_state_is_synchronized(OS%MOM_CSp, adv_dyn=.true.)
        elseif ((modulo(n,nts)==0) .or. (n==n_max)) then
          dtdia = dt_dyn*(n - n_last_thermo)
          n_last_thermo = n
          step_thermo = .true.
        endif

        if (step_thermo) then
          ! Back up Time2 to the start of the thermodynamic segment.
          Time2 = Time2 - set_time(int(floor(OS%US%T_to_s*(dtdia - dt_dyn) + 0.5)))
          call step_MOM(OS%forces, OS%fluxes, OS%sfc_state, Time2, dtdia, OS%MOM_CSp, &
                        Waves=OS%Waves, do_dynamics=.false., do_thermodynamics=.true., &
                        start_cycle=.false., end_cycle=(n==n_max), cycle_length=dt_coupling)
        endif
      endif

      t_elapsed_seg = t_elapsed_seg + dt_dyn
      Time2 = Time1 + set_time(int(floor(OS%US%T_to_s*t_elapsed_seg + 0.5)))
    enddo
  endif

  OS%Time = Master_time + Ocean_coupling_time_step
  OS%nstep = OS%nstep + 1

  call linear_shelf_diagnostic_fluxes(OS%Ice_shelf_CSp, OS%grid, OS%US, OS%forces, OS%fluxes, .true.)

  call mech_forcing_diags(OS%forces, dt_coupling, OS%grid, OS%Time, OS%diag, OS%forcing_CSp%handles)

  if (OS%fluxes%fluxes_used) then
    if (cesm_coupled) then
      call forcing_diagnostics(OS%fluxes, OS%sfc_state, OS%grid, OS%US, OS%Time, OS%diag, &
                               OS%forcing_CSp%handles, enthalpy=.true.)
    else
      call forcing_diagnostics(OS%fluxes, OS%sfc_state, OS%grid, OS%US, OS%Time, OS%diag, OS%forcing_CSp%handles)
    endif
  endif

  call linear_shelf_diagnostic_fluxes(OS%Ice_shelf_CSp, OS%grid, OS%US, OS%forces, OS%fluxes, .false.)

  !only make ice-shelf frazil adjustments if sfc_state%frazil was updated (do_thermo=True)
  if (do_thermo .and. OS%use_ice_shelf .and. allocated(OS%sfc_state%frazil)) &
    call adjust_ice_sheet_frazil(OS%sfc_state, OS%fluxes, OS%Ice_shelf_CSp)

! Translate state into Ocean.
!  call convert_state_to_ocean_type(OS%sfc_state, Ocean_sfc, OS%grid, &
!                                   Ice_ocean_boundary%p, OS%press_to_z)
  call convert_state_to_ocean_type(OS%sfc_state, Ocean_sfc, OS%grid, OS%US)
  call coupler_type_send_data(Ocean_sfc%fields, OS%Time)

  call callTree_leave("update_ocean_model()")
end subroutine update_ocean_model

!> This subroutine writes out the ocean model restart file.
subroutine ocean_model_restart(OS, timestamp, restartname, stoch_restartname, num_rest_files, restart_directory, &
                               additional_restart_directory)
  type(ocean_state_type),     pointer    :: OS !< A pointer to the structure containing the
                                               !! internal ocean state being saved to a restart file
  character(len=*), optional, intent(in) :: timestamp !< An optional timestamp string that should be
                                               !! prepended to the file name. (Currently this is unused.)
  character(len=*), optional, intent(in) :: restartname !< Name of restart file to use
                                               !! This option distinguishes the cesm interface from the
                                               !! non-cesm interface
  character(len=*), optional, intent(in) :: stoch_restartname !< Name of restart file to use
                                               !! This option distinguishes the cesm interface from the
                                               !! non-cesm interface
  integer, optional, intent(out)         :: num_rest_files !< number of restart files written
  character(len=*), optional, intent(in) :: restart_directory !< Directory for MOM restart output.
  character(len=*), optional, intent(in) :: additional_restart_directory !< Directory for shelf restarts.

  character(len=200) :: restart_dir, additional_restart_dir

  if (present(restart_directory)) then
    restart_dir = restart_directory
  else
    restart_dir = OS%dirs%restart_output_dir
  endif
  additional_restart_dir = restart_dir
  if (present(additional_restart_directory)) additional_restart_dir = additional_restart_directory

  if (.not.MOM_state_is_synchronized(OS%MOM_CSp)) &
      call MOM_error(WARNING, "End of MOM_main reached with inconsistent "//&
         "dynamics and advective times.  Additional restart fields "//&
         "that have not been coded yet would be required for reproducibility.")
  if (.not.OS%fluxes%fluxes_used) call MOM_error(FATAL, "ocean_model_restart "//&
      "was called with unused buoyancy fluxes.  For conservation, the ocean "//&
      "restart files can only be created after the buoyancy forcing is applied.")

  if (present(restartname)) then
    call save_MOM_restart(OS%MOM_CSp, restart_dir, OS%Time, &
        OS%grid, GV=OS%GV, filename=restartname, num_rest_files=num_rest_files)
    call forcing_save_restart(OS%forcing_CSp, OS%grid, OS%Time, &
         restart_dir) ! Is this needed?
    if (OS%use_ice_shelf) then
      call ice_shelf_save_restart(OS%Ice_shelf_CSp, OS%Time, additional_restart_dir)
    endif
  else
    if (BTEST(OS%Restart_control,1)) then
      call save_MOM_restart(OS%MOM_CSp, restart_dir, OS%Time, &
          OS%grid, time_stamped=.true., GV=OS%GV)
      call forcing_save_restart(OS%forcing_CSp, OS%grid, OS%Time, &
           restart_dir, time_stamped=.true.)
      if (OS%use_ice_shelf) then
        call ice_shelf_save_restart(OS%Ice_shelf_CSp, OS%Time, additional_restart_dir, .true.)
      endif
    endif
    if (BTEST(OS%Restart_control,0)) then
      call save_MOM_restart(OS%MOM_CSp, restart_dir, OS%Time, &
          OS%grid, GV=OS%GV)
      call forcing_save_restart(OS%forcing_CSp, OS%grid, OS%Time, &
           restart_dir)
      if (OS%use_ice_shelf) then
        call ice_shelf_save_restart(OS%Ice_shelf_CSp, OS%Time, additional_restart_dir)
      endif
    endif
  endif
  if (present(stoch_restartname)) then
    if (OS%do_sppt .OR. OS%pert_epbl) then
      call write_stoch_restart_ocn(trim(additional_restart_dir)//trim(stoch_restartname))
    endif
  endif

end subroutine ocean_model_restart
! </SUBROUTINE> NAME="ocean_model_restart"

!> ocean_model_end terminates the model run, saving the ocean state in a restart
!! and deallocating any data associated with the ocean.
subroutine ocean_model_end(Ocean_sfc, Ocean_state, Time, write_restart)
  type(ocean_public_type), intent(inout) :: Ocean_sfc   !< An ocean_public_type structure that is
                                                        !! to be deallocated upon termination.
  type(ocean_state_type),  pointer       :: Ocean_state !< A pointer to the structure containing
                                                        !! the internal ocean state to be deallocated
                                                        !! upon termination.
  type(time_type),         intent(in)    :: Time        !< The model time, used for writing restarts.
  logical,                 intent(in)    :: write_restart !< true => write restart file

  if (write_restart) call ocean_model_save_restart(Ocean_state, Time)
  call diag_mediator_end(Time, Ocean_state%diag, end_diag_manager=.true.)
  call MOM_end(Ocean_state%MOM_CSp)
  if (Ocean_state%use_ice_shelf) call ice_shelf_end(Ocean_state%Ice_shelf_CSp)
end subroutine ocean_model_end

!> ocean_model_save_restart causes restart files associated with the ocean to be
!! written out.
subroutine ocean_model_save_restart(OS, Time, directory, filename_suffix)
  type(ocean_state_type),     pointer    :: OS  !< A pointer to the structure containing the
                                                !! internal ocean state (in).
  type(time_type),            intent(in) :: Time !< The model time at this call, needed for writing files.
  character(len=*), optional, intent(in) :: directory  !<  An optional directory into which to
                                                !! write these restart files.
  character(len=*), optional, intent(in) :: filename_suffix !< An optional suffix (e.g., a time-stamp)
                                                !! to append to the restart file names.
! Note: This is a new routine - it will need to exist for the new incremental
!   checkpointing.  It will also be called by ocean_model_end, giving the same
!   restart behavior as now in FMS.
  character(len=200) :: restart_dir

  if (.not.MOM_state_is_synchronized(OS%MOM_CSp)) &
    call MOM_error(WARNING, "ocean_model_save_restart called with inconsistent "//&
         "dynamics and advective times.  Additional restart fields "//&
         "that have not been coded yet would be required for reproducibility.")
  if (.not.OS%fluxes%fluxes_used) call MOM_error(FATAL, "ocean_model_save_restart "//&
       "was called with unused buoyancy fluxes.  For conservation, the ocean "//&
       "restart files can only be created after the buoyancy forcing is applied.")

  if (present(directory)) then ; restart_dir = directory
  else ; restart_dir = OS%dirs%restart_output_dir ; endif

  call save_MOM_restart(OS%MOM_CSp, restart_dir, Time, OS%grid, GV=OS%GV)

  call forcing_save_restart(OS%forcing_CSp, OS%grid, Time, restart_dir)

  if (OS%use_ice_shelf) then
    call ice_shelf_save_restart(OS%Ice_shelf_CSp, OS%Time, './RESTART/') ! OS%dirs%restart_output_dir)
  endif
end subroutine ocean_model_save_restart

!> Initialize the public ocean type
subroutine initialize_ocean_public_type(input_domain, Ocean_sfc, diag, gas_fields_ocn)
  type(MOM_domain_type),   intent(in)    :: input_domain !< The ocean model domain description
  type(ocean_public_type), intent(inout) :: Ocean_sfc !< A structure containing various publicly
                                              !! visible ocean surface properties after
                                              !! initialization, whose elements are allocated here.
  type(diag_ctrl),         intent(in)    :: diag  !< A structure that regulates diagnostic output
  type(coupler_1d_bc_type), &
                 optional, intent(in)    :: gas_fields_ocn !< If present, this type describes the
                                              !! ocean and surface-ice fields that will participate
                                              !! in the calculation of additional gas or other
                                              !! tracer fluxes.

  integer :: xsz, ysz, layout(2)
  ! ice-ocean-boundary fields are always allocated using absolute indicies
  ! and have no halos.
  integer :: isc, iec, jsc, jec

  call clone_MOM_domain(input_domain, Ocean_sfc%Domain, halo_size=0, symmetric=.false.)

  call get_domain_extent(Ocean_sfc%Domain, isc, iec, jsc, jec)

  allocate(Ocean_sfc%t_surf (isc:iec,jsc:jec),  &  ! time averaged sst (Kelvin) passed to atmosphere/ice model
           Ocean_sfc%s_surf (isc:iec,jsc:jec),  &  ! time averaged sss (psu) passed to atmosphere/ice models
           Ocean_sfc%u_surf (isc:iec,jsc:jec),  &  ! time averaged u-current (m/sec) passed to atmosphere/ice models
           Ocean_sfc%v_surf (isc:iec,jsc:jec),  &  ! time averaged v-current (m/sec)  passed to atmosphere/ice models
           Ocean_sfc%sea_lev(isc:iec,jsc:jec),  &  ! time averaged thickness of top model grid cell (m) plus
                                                   ! patm/rho0/grav
           Ocean_sfc%frazil (isc:iec,jsc:jec),  &  ! time accumulated frazil (J/m^2) passed to ice model
           Ocean_sfc%melt_potential(isc:iec,jsc:jec), &  ! time accumulated melt potential (J/m^2) passed to ice model
           Ocean_sfc%area   (isc:iec,jsc:jec),  &
           Ocean_sfc%OBLD   (isc:iec,jsc:jec),  &  ! ocean boundary layer depth, in m
           Ocean_sfc%fco2_ocn(isc:iec,jsc:jec), &  ! time averaged co2 flux (kg/m^2/s) passed to atmosphere model
           source=0.0)

  Ocean_sfc%axes    = diag%axesT1%handles !diag axes to be used by coupler tracer flux diagnostics

  if (present(gas_fields_ocn)) then
    call coupler_type_spawn(gas_fields_ocn, Ocean_sfc%fields, (/isc,isc,iec,iec/), &
                              (/jsc,jsc,jec,jec/), suffix = '_ocn', as_needed=.true.)
  endif

end subroutine initialize_ocean_public_type

!> This subroutine translates the coupler's ocean_data_type into MOM's
!! surface state variable.  This may eventually be folded into the MOM
!! code that calculates the surface state in the first place.
!! Note the offset in the arrays because the ocean_data_type has no
!! halo points in its arrays and always uses absolute indicies.
subroutine convert_state_to_ocean_type(sfc_state, Ocean_sfc, G, US, patm, press_to_z)
  type(surface),         intent(inout) :: sfc_state !< A structure containing fields that
                                               !! describe the surface state of the ocean.
  type(ocean_public_type), &
                 target, intent(inout) :: Ocean_sfc !< A structure containing various publicly
                                               !! visible ocean surface fields, whose elements
                                               !! have their data set here.
  type(ocean_grid_type), intent(inout) :: G    !< The ocean's grid structure
  type(unit_scale_type), intent(in)    :: US   !< A dimensional unit scaling type
  real,        optional, intent(in)    :: patm(:,:)  !< The pressure at the ocean surface, in Pa.
  real,        optional, intent(in)    :: press_to_z !< A conversion factor between pressure and
                                               !! ocean depth in m, usually 1/(rho_0*g), in m Pa-1.
  ! Local variables
  real :: IgR0
  character(len=48)  :: val_str
  integer :: isc_bnd, iec_bnd, jsc_bnd, jec_bnd
  integer :: i, j, i0, j0, is, ie, js, je

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec
  call pass_vector(sfc_state%u, sfc_state%v, G%Domain)

  call get_domain_extent(Ocean_sfc%Domain, isc_bnd, iec_bnd, jsc_bnd, jec_bnd)
  if (present(patm)) then
    ! Check that the inidicies in patm are (isc_bnd:iec_bnd,jsc_bnd:jec_bnd).
    if (.not.present(press_to_z)) call MOM_error(FATAL, &
        'convert_state_to_ocean_type: press_to_z must be present if patm is.')
  endif

  i0 = is - isc_bnd ; j0 = js - jsc_bnd
  if (sfc_state%T_is_conT) then
    ! Convert the surface T from conservative T to potential T.
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%t_surf(i,j) = gsw_pt_from_ct(US%S_to_ppt*sfc_state%SSS(i+i0,j+j0), &
                               US%C_to_degC*sfc_state%SST(i+i0,j+j0)) + CELSIUS_KELVIN_OFFSET
    enddo ; enddo
  else
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%t_surf(i,j) = US%C_to_degC*sfc_state%SST(i+i0,j+j0) + CELSIUS_KELVIN_OFFSET
    enddo ; enddo
  endif
  if (sfc_state%S_is_absS) then
    ! Convert the surface S from absolute salinity to practical salinity.
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%s_surf(i,j) = gsw_sp_from_sr(US%S_to_ppt*sfc_state%SSS(i+i0,j+j0))
    enddo ; enddo
  else
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%s_surf(i,j) = US%S_to_ppt*sfc_state%SSS(i+i0,j+j0)
    enddo ; enddo
  endif

  if (present(patm)) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%sea_lev(i,j) = US%Z_to_m * sfc_state%sea_lev(i+i0,j+j0) + patm(i,j) * press_to_z
      Ocean_sfc%area(i,j) = US%L_to_m**2 * G%areaT(i+i0,j+j0)
    enddo ; enddo
  else
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%sea_lev(i,j) = US%Z_to_m * sfc_state%sea_lev(i+i0,j+j0)
      Ocean_sfc%area(i,j) = US%L_to_m**2 * G%areaT(i+i0,j+j0)
    enddo ; enddo
  endif

  if (allocated(sfc_state%frazil)) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%frazil(i,j) = US%Q_to_J_kg*US%RZ_to_kg_m2 * sfc_state%frazil(i+i0,j+j0)
    enddo ; enddo
  endif

  if (allocated(sfc_state%melt_potential)) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%melt_potential(i,j) = US%Q_to_J_kg*US%RZ_to_kg_m2 * sfc_state%melt_potential(i+i0,j+j0)
    enddo ; enddo
  endif

  if (allocated(sfc_state%Hml)) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%OBLD(i,j) = US%Z_to_m * sfc_state%Hml(i+i0,j+j0)
    enddo ; enddo
  endif

  if (allocated(sfc_state%fco2)) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%fco2_ocn(i,j) = US%RZ_T_to_kg_m2s * sfc_state%fco2(i+i0,j+j0)
    enddo ; enddo
  endif

  if (Ocean_sfc%stagger == AGRID) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%u_surf(i,j) = G%mask2dT(i+i0,j+j0) * US%L_T_to_m_s * &
                0.5*(sfc_state%u(I+i0,j+j0)+sfc_state%u(I-1+i0,j+j0))
      Ocean_sfc%v_surf(i,j) = G%mask2dT(i+i0,j+j0) * US%L_T_to_m_s * &
                0.5*(sfc_state%v(i+i0,J+j0)+sfc_state%v(i+i0,J-1+j0))
    enddo ; enddo
  elseif (Ocean_sfc%stagger == BGRID_NE) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%u_surf(i,j) = G%mask2dBu(I+i0,J+j0) * US%L_T_to_m_s * &
                0.5*(sfc_state%u(I+i0,j+j0)+sfc_state%u(I+i0,j+j0+1))
      Ocean_sfc%v_surf(i,j) = G%mask2dBu(I+i0,J+j0) * US%L_T_to_m_s * &
                0.5*(sfc_state%v(i+i0,J+j0)+sfc_state%v(i+i0+1,J+j0))
    enddo ; enddo
  elseif (Ocean_sfc%stagger == CGRID_NE) then
    do j=jsc_bnd,jec_bnd ; do i=isc_bnd,iec_bnd
      Ocean_sfc%u_surf(i,j) = G%mask2dCu(I+i0,j+j0) * US%L_T_to_m_s * sfc_state%u(I+i0,j+j0)
      Ocean_sfc%v_surf(i,j) = G%mask2dCv(i+i0,J+j0) * US%L_T_to_m_s * sfc_state%v(i+i0,J+j0)
    enddo ; enddo
  else
    write(val_str, '(I8)') Ocean_sfc%stagger
    call MOM_error(FATAL, "convert_state_to_ocean_type: "//&
      "Ocean_sfc%stagger has the unrecognized value of "//trim(val_str))
  endif

  if (coupler_type_initialized(sfc_state%tr_fields)) then
    if (.not.coupler_type_initialized(Ocean_sfc%fields)) then
      call MOM_error(FATAL, "convert_state_to_ocean_type: "//&
               "Ocean_sfc%fields has not been initialized.")
    endif
    call coupler_type_copy_data(sfc_state%tr_fields, Ocean_sfc%fields)
  endif

end subroutine convert_state_to_ocean_type

!>   This subroutine extracts the surface properties from the ocean's internal
!! state and stores them in the ocean type returned to the calling ice model.
!! It has to be separate from the ocean_initialization call because the coupler
!! module allocates the space for some of these variables.
subroutine ocean_model_init_sfc(OS, Ocean_sfc)
  type(ocean_state_type),  pointer       :: OS  !< The structure with the complete ocean state
  type(ocean_public_type), intent(inout) :: Ocean_sfc !< A structure containing various publicly
                                !! visible ocean surface properties after initialization, whose
                                !! elements have their data set here.
  integer :: is, ie, js, je

  is = OS%grid%isc ; ie = OS%grid%iec ; js = OS%grid%jsc ; je = OS%grid%jec
  call coupler_type_spawn(Ocean_sfc%fields, OS%sfc_state%tr_fields, &
                          (/is,is,ie,ie/), (/js,js,je,je/), as_needed=.true.)

  call extract_surface_state(OS%MOM_CSp, OS%sfc_state)

  if (OS%use_ice_shelf .and. allocated(OS%sfc_state%frazil)) &
    call adjust_ice_sheet_frazil(OS%sfc_state, OS%fluxes, OS%Ice_shelf_CSp)

  call convert_state_to_ocean_type(OS%sfc_state, Ocean_sfc, OS%grid, OS%US)

end subroutine ocean_model_init_sfc

!> ocean_model_flux_init is used to initialize properties of the air-sea fluxes
!! as determined by various run-time parameters.  It can be called from
!! non-ocean PEs, or PEs that have not yet been initialzed, and it can safely
!! be called multiple times.
subroutine ocean_model_flux_init(OS, verbosity)
  type(ocean_state_type), optional, pointer :: OS  !< An optional pointer to the ocean state,
                                             !! used to figure out if this is an ocean PE that
                                             !! has already been initialized.
  integer, optional, intent(in) :: verbosity !< A 0-9 integer indicating a level of verbosity.

  logical :: OS_is_set
  integer :: verbose

  OS_is_set = .false. ; if (present(OS)) OS_is_set = associated(OS)

  ! Use this to control the verbosity of output; consider rethinking this logic later.
  verbose = 5 ; if (OS_is_set) verbose = 3
  if (present(verbosity)) verbose = verbosity

  call call_tracer_flux_init(verbosity=verbose)

end subroutine ocean_model_flux_init

!> This interface allows certain properties that are stored in the ocean_state_type to be
!! obtained.
subroutine query_ocean_state(OS, use_waves, NumWaveBands, Wavenumbers, unscale, wave_method, use_MARBL)
  type(ocean_state_type),       intent(in)  :: OS      !< The structure with the complete ocean state
  logical,            optional, intent(out) :: use_waves !< Indicates whether surface waves are in use
  integer,            optional, intent(out) :: NumWaveBands !< If present, this gives the number of
                                                       !! wavenumber partitions in the wave discretization
  real, dimension(:), optional, intent(out) :: Wavenumbers !< If present, this gives the characteristic
                                                       !! wavenumbers of the wave discretization [m-1 or Z-1 ~> m-1]
  logical,            optional, intent(in)  :: unscale !< If present and true, undo any dimensional
                                                       !! rescaling and return dimensional values in MKS units
  character(len=40),  optional, intent(out) :: wave_method !< Wave coupling method.
  logical,            optional, intent(out) :: use_MARBL !< Indicates whether MARBL is in use.

  logical :: undo_scaling
  undo_scaling = .false. ; if (present(unscale)) undo_scaling = unscale

  if (present(use_waves)) use_waves = OS%use_waves
  if (present(NumWaveBands)) call query_wave_properties(OS%Waves, NumBands=NumWaveBands)
  if (present(Wavenumbers) .and. undo_scaling) then
    call query_wave_properties(OS%Waves, WaveNumbers=WaveNumbers, US=OS%US)
  elseif (present(Wavenumbers)) then
    call query_wave_properties(OS%Waves, WaveNumbers=WaveNumbers)
  endif
  if (present(wave_method)) wave_method = OS%wave_method
  if (present(use_MARBL)) use_MARBL = OS%use_MARBL

end subroutine query_ocean_state

!> Ocean_stock_pe - returns the integrated stocks of heat, water, etc. for conservation checks.
!!   Because of the way FMS is coded, only the root PE has the integrated amount,
!!   while all other PEs get 0.
subroutine Ocean_stock_pe(OS, index, value, time_index)
  use stock_constants_mod, only : ISTOCK_WATER, ISTOCK_HEAT,ISTOCK_SALT
  type(ocean_state_type), pointer     :: OS         !< A structure containing the internal ocean state.
                                                    !! The data in OS is intent in.
  integer,                intent(in)  :: index      !< The stock index for the quantity of interest.
  real,                   intent(out) :: value      !< Sum returned for the conservation quantity of interest.
  integer,      optional, intent(in)  :: time_index !< An unused optional argument, present only for
                                                    !! interfacial compatibility with other models.
! Arguments: OS - A structure containing the internal ocean state.
!  (in)      index - Index of conservation quantity of interest.
!  (in)      value -  Sum returned for the conservation quantity of interest.
!  (in,opt)  time_index - Index for time level to use if this is necessary.

  real :: salt

  value = 0.0
  if (.not.associated(OS)) return
  if (.not.OS%is_ocean_pe) return

  select case (index)
    case (ISTOCK_WATER)  ! Return the mass of fresh water in the ocean in kg.
      if (OS%GV%Boussinesq) then
        call get_ocean_stocks(OS%MOM_CSp, mass=value, on_PE_only=.true.)
      else  ! In non-Boussinesq mode, the mass of salt needs to be subtracted.
        call get_ocean_stocks(OS%MOM_CSp, mass=value, salt=salt, on_PE_only=.true.)
        value = value - salt
      endif
    case (ISTOCK_HEAT)  ! Return the heat content of the ocean in J.
      call get_ocean_stocks(OS%MOM_CSp, heat=value, on_PE_only=.true.)
    case (ISTOCK_SALT)  ! Return the mass of the salt in the ocean in kg.
      call get_ocean_stocks(OS%MOM_CSp, salt=value, on_PE_only=.true.)
    case default ; value = 0.0
  end select
  ! If the FMS coupler is changed so that Ocean_stock_PE is only called on
  ! ocean PEs, uncomment the following and eliminate the on_PE_only flags above.
  !  if (.not.is_root_pe()) value = 0.0

end subroutine Ocean_stock_pe

!> Write out checksums for fields from the ocean surface state
subroutine ocean_public_type_chksum(id, timestep, ocn)

  character(len=*),        intent(in) :: id  !< An identifying string for this call
  integer,                 intent(in) :: timestep !< The number of elapsed timesteps
  type(ocean_public_type), intent(in) :: ocn !< A structure containing various publicly
                                             !! visible ocean surface fields.
  ! Local variables
  integer(kind=int64) :: chks ! A checksum for the field
  logical :: root    ! True only on the root PE

  root = is_root_pe()

  if (root) write(stdout,*) "BEGIN CHECKSUM(ocean_type):: ", id, timestep
  chks = field_chksum(ocn%t_surf ) ; if (root) write(stdout,100) 'ocean%t_surf   ', chks
  chks = field_chksum(ocn%s_surf ) ; if (root) write(stdout,100) 'ocean%s_surf   ', chks
  chks = field_chksum(ocn%u_surf ) ; if (root) write(stdout,100) 'ocean%u_surf   ', chks
  chks = field_chksum(ocn%v_surf ) ; if (root) write(stdout,100) 'ocean%v_surf   ', chks
  chks = field_chksum(ocn%sea_lev) ; if (root) write(stdout,100) 'ocean%sea_lev  ', chks
  chks = field_chksum(ocn%frazil ) ; if (root) write(stdout,100) 'ocean%frazil   ', chks
  chks = field_chksum(ocn%melt_potential) ; if (root) write(stdout,100) 'ocean%melt_potential   ', chks
  call coupler_type_write_chksums(ocn%fields, stdout, 'ocean%')
100 FORMAT("   CHECKSUM::",A20," = ",Z20)

end subroutine ocean_public_type_chksum

subroutine get_ocean_grid(OS, Gridp)
  ! Obtain the ocean grid.
  type(ocean_state_type) :: OS
  type(ocean_grid_type) , pointer :: Gridp

  Gridp => OS%grid
  return
end subroutine get_ocean_grid

!> Converts remapped GLC geometry into the shelf load used by MOM6's prescribed-movement pathway.
subroutine update_ice_shelf_load_from_glc(OS, thickness_m, base_elevation_m, floating_fraction, &
                                          floating_load_thickness_m, bed_elevation_m, grounded_fraction, &
                                          is, ie, js, je, fraction_threshold, load_fraction_threshold, &
                                          continuous_floating_load, fraction_tolerance, &
                                          cavity_min_depth_m, &
                                          startup_tolerance_kg_m2, allow_restart_load_transition, &
                                          loaded_cells, floating_cells, total_load_thickness_m, &
                                          load_contract, rule_support)
  type(ocean_state_type), intent(inout) :: OS !< Complete ocean state.
  integer, intent(in) :: is, ie, js, je !< Bounds of the remapped GLC fields.
  real(real64), intent(in) :: thickness_m(is:ie,js:je) !< Remapped ice thickness [m].
  real(real64), intent(in) :: base_elevation_m(is:ie,js:je) !< Ice base elevation, positive upward [m].
  real(real64), intent(in) :: floating_fraction(is:ie,js:je) !< Remapped floating fraction [nondim].
  real(real64), intent(in) :: floating_load_thickness_m(is:ie,js:je) !< Remapped floating load thickness [m].
  real(real64), intent(in) :: bed_elevation_m(is:ie,js:je) !< Bed elevation, positive upward [m].
  real(real64), intent(in) :: grounded_fraction(is:ie,js:je) !< Remapped grounded fraction [nondim].
  real(real64), intent(in) :: fraction_threshold !< Floating melt classification threshold [nondim].
  real(real64), intent(in) :: load_fraction_threshold !< Full-cell load threshold; zero is legacy [nondim].
  logical, intent(in) :: continuous_floating_load !< Use conservative floating load instead of categorical load.
  real(real64), intent(in) :: fraction_tolerance !< Allowed fraction overshoot [nondim].
  real(real64), intent(in) :: cavity_min_depth_m !< Minimum floating cavity gap [m].
  real(real64), intent(in) :: startup_tolerance_kg_m2 !< Allowed initial load mismatch [kg m-2].
  logical, intent(in) :: allow_restart_load_transition !< Permit the expected first continuation-load transition.
  integer, intent(out), optional :: loaded_cells !< Number of locally loaded cells.
  integer, intent(out), optional :: floating_cells !< Number of locally melt-eligible cells.
  real(real64), intent(in), optional :: total_load_thickness_m(is:ie,js:je) !< Total ice load [m].
  character(len=*), intent(in), optional :: load_contract !< Explicit conservative load selection.
  real(real64), intent(in), optional :: rule_support(is:ie,js:je) !< Full-cell support [nondim].

  ! Local variables
  integer :: i, j, ig, jg
  integer :: loaded_cells_local, floating_cells_local
  integer :: replay_index
  real :: replay_seconds
  real, allocatable :: replay_field(:,:)
  character(len=1024) :: replay_file
  character(len=320) :: replay_message

  integer :: gis, gie, gjs, gje
  real(real64) :: base_to_bed !< Vertical gap between the ice base and bed [m].
  real(real64) :: floating !< Clipped floating fraction [nondim].
  real(real64) :: grounded !< Clipped grounded fraction [nondim].
  real(real64) :: total_fraction !< Clipped total ice coverage [nondim].
  real(real64), allocatable :: thickness_local(:,:) !< Ice thickness on the MOM computational domain [m].
  real(real64), allocatable :: load_fraction(:,:) !< Full-cell mechanical load classification [nondim].
  real(real64), allocatable :: melt_eligibility(:,:) !< Full-cell floating melt classification [nondim].

  if (.not. OS%use_ice_shelf .or. .not. associated(OS%Ice_shelf_CSp)) &
    call MOM_error(FATAL, "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: ice shelves are inactive.")
  if ((fraction_threshold <= 0.0_real64) .or. (fraction_threshold > 1.0_real64)) &
    call MOM_error(FATAL, &
      "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: fraction threshold is outside (0,1].")
  if ((load_fraction_threshold < 0.0_real64) .or. (load_fraction_threshold > 1.0_real64)) &
    call MOM_error(FATAL, &
      "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: load fraction threshold is outside [0,1].")

  if (present(load_contract)) then
    if (trim(load_contract) == "all_ice") then
      if (.not. present(total_load_thickness_m)) &
        call MOM_error(FATAL, "update_ice_shelf_load_from_glc: all_ice requires total load")
      ! A warm-start intervention backfills endpoint total load while the original
      ! ocean-bound geometry can describe the preceding exchange.  Comparing
      ! their magnitudes would compare different ice states.  Bound the total
      ! against contemporaneous thickness at its ISSM source instead.
      if (any(.not. ieee_is_finite(total_load_thickness_m)) .or. &
          any(total_load_thickness_m < 0.0_real64) .or. &
          any(total_load_thickness_m >= 1.0e30_real64)) &
        call MOM_error(FATAL, "update_ice_shelf_load_from_glc: invalid total load [m]")
    endif
  endif

  gis = OS%grid%isc ; gie = OS%grid%iec ; gjs = OS%grid%jsc ; gje = OS%grid%jec
  allocate(thickness_local(gis:gie,gjs:gje), source=0.0_real64)
  allocate(load_fraction(gis:gie,gjs:gje), source=0.0_real64)
  allocate(melt_eligibility(gis:gie,gjs:gje), source=0.0_real64)
  loaded_cells_local = 0 ; floating_cells_local = 0

  do j=js,je
    jg = j + gjs - js
    do i=is,ie
      ig = i + gis - is
      if (.not. ieee_is_finite(thickness_m(i,j)) .or. &
          .not. ieee_is_finite(base_elevation_m(i,j)) .or. &
          .not. ieee_is_finite(bed_elevation_m(i,j)) .or. &
          .not. ieee_is_finite(floating_fraction(i,j)) .or. &
          .not. ieee_is_finite(floating_load_thickness_m(i,j)) .or. &
          .not. ieee_is_finite(grounded_fraction(i,j))) &
        call MOM_error(FATAL, &
          "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: non-finite GLC geometry.")
      if ((thickness_m(i,j) < 0.0_real64) .or. &
          (floating_load_thickness_m(i,j) < 0.0_real64) .or. &
          (floating_load_thickness_m(i,j) > thickness_m(i,j) + &
            fraction_tolerance * max(1.0_real64, thickness_m(i,j))) .or. &
          (floating_fraction(i,j) < -fraction_tolerance) .or. &
          (grounded_fraction(i,j) < -fraction_tolerance) .or. &
          (floating_fraction(i,j) > 1.0_real64 + fraction_tolerance) .or. &
          (grounded_fraction(i,j) > 1.0_real64 + fraction_tolerance) .or. &
          (floating_fraction(i,j) + grounded_fraction(i,j) > 1.0_real64 + fraction_tolerance)) &
        call MOM_error(FATAL, &
          "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: invalid remapped ice fractions.")

      floating = min(1.0_real64, max(0.0_real64, floating_fraction(i,j)))
      grounded = min(1.0_real64, max(0.0_real64, grounded_fraction(i,j)))
      total_fraction = min(1.0_real64, floating + grounded)
      if (continuous_floating_load) then
        thickness_local(ig,jg) = floating_load_thickness_m(i,j)
      else
        thickness_local(ig,jg) = thickness_m(i,j)
      endif
      base_to_bed = base_elevation_m(i,j) - bed_elevation_m(i,j)

      ! The opt-in continuous pathway uses the separately remapped H*floating
      ! extensive field.  Otherwise, preserve the Phase 1 categorical load:
      ! zero selects any coverage and a positive value selects a threshold.
      if (continuous_floating_load .and. &
          (floating > fraction_tolerance) .and. &
          (floating_load_thickness_m(i,j) > 0.0_real64)) then
        load_fraction(ig,jg) = 1.0_real64
        loaded_cells_local = loaded_cells_local + 1
      elseif ((.not.continuous_floating_load) .and. &
          (((load_fraction_threshold == 0.0_real64) .and. &
             (total_fraction > fraction_tolerance)) .or. &
            ((load_fraction_threshold > 0.0_real64) .and. &
             (total_fraction >= load_fraction_threshold))) .and. &
          (thickness_m(i,j) > 0.0_real64)) then
        load_fraction(ig,jg) = 1.0_real64
        loaded_cells_local = loaded_cells_local + 1
      endif
      ! Mechanical loading and basal melt ownership are independent.
      if (present(load_contract)) then
        if (trim(load_contract) == "all_ice") then
          thickness_local(ig,jg) = total_load_thickness_m(i,j)
          load_fraction(ig,jg) = 0.0_real64
          if (total_load_thickness_m(i,j) > 0.0_real64) load_fraction(ig,jg) = 1.0_real64
        endif
      endif
      if ((floating >= fraction_threshold) .and. (floating > grounded)) then
        ! A flotation flag does not by itself imply a resolvable ocean cavity.
        ! Retain the mechanical load in a subcritical/vanishing column, but do
        ! not apply basal exchange until the base-to-bed gap exceeds the
        ! configured cavity threshold.  A resolvable floating cavity must lie
        ! inside the static wettable envelope.
        if (base_to_bed > cavity_min_depth_m) then
          if (OS%grid%mask2dT(ig,jg) <= 0.0) &
            call MOM_error(FATAL, &
              "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: floating ice lies outside "// &
              "the wettable envelope.")
          melt_eligibility(ig,jg) = 1.0_real64
          floating_cells_local = floating_cells_local + 1
        endif
      elseif ((load_fraction(ig,jg) > 0.0_real64) .and. &
              (base_to_bed > cavity_min_depth_m) .and. (OS%grid%mask2dT(ig,jg) <= 0.0)) then
        call MOM_error(FATAL, &
          "mom_ocean_model_nuopc.F90, update_ice_shelf_load_from_glc: ocean-connected ice lies outside the envelope.")
      endif
    enddo
  enddo

  if (len_trim(OS%prescribed_shelf_prefix) > 0) then
    if (OS%prescribed_shelf_interval_s <= 0.0) &
      call MOM_error(FATAL, 'Nonpositive prescribed geometry interval')
    replay_seconds = time_type_to_real(OS%Time)-OS%prescribed_shelf_origin_s
    if (replay_seconds < 0.0) call MOM_error(FATAL, 'Negative prescribed geometry clock')
    replay_index = floor(replay_seconds/OS%prescribed_shelf_interval_s)
    write(replay_file,'(a,i6.6,a)') trim(OS%prescribed_shelf_prefix), replay_index, '.nc'
    if (.not.file_exists(trim(replay_file))) call MOM_error(FATAL, 'Missing prescribed geometry: '//trim(replay_file))
    allocate(replay_field(OS%grid%isd:OS%grid%ied,OS%grid%jsd:OS%grid%jed), source=0.0)
    call MOM_read_data(trim(replay_file), 'load_thickness_m', replay_field, OS%grid%Domain)
    do j=gjs,gje ; do i=gis,gie
      thickness_local(i,j) = real(replay_field(i,j),real64)
      load_fraction(i,j) = 0.0_real64
      if (thickness_local(i,j) > 0.0_real64) load_fraction(i,j) = 1.0_real64
    enddo ; enddo
    call MOM_read_data(trim(replay_file), 'melt_eligibility', replay_field, OS%grid%Domain)
    do j=gjs,gje ; do i=gis,gie
      melt_eligibility(i,j) = real(replay_field(i,j),real64)
    enddo ; enddo
    deallocate(replay_field)
    write(replay_message,'(a,i0,a,es23.15,a)') 'PRESCRIBED_SHELF_DIAGNOSTIC index=', replay_index, &
        ' elapsed_s=', replay_seconds, ' archived load/melt mask override live imports'
    call MOM_mesg(replay_message)
  endif

  if (present(rule_support)) call set_sensitivity_exchange_support(OS%Ice_shelf_CSp, &
       OS%grid, rule_support, is, ie, js, je)
  loaded_cells_local = count(load_fraction > 0.0_real64)
  call update_coupled_shelf_load(OS%Ice_shelf_CSp, OS%grid, OS%US, thickness_local, &
       load_fraction, melt_eligibility, gis, gie, gjs, gje, startup_tolerance_kg_m2, &
       allow_restart_load_transition, fluxes=OS%fluxes, flux_tmp=OS%flux_tmp)

  if (present(loaded_cells)) loaded_cells = loaded_cells_local
  if (present(floating_cells)) floating_cells = floating_cells_local
  deallocate(thickness_local, load_fraction, melt_eligibility)
end subroutine update_ice_shelf_load_from_glc

!> Returns the legacy nonnegative ice-equivalent basal melt rate.
subroutine query_icesheet_basal_melt_rate(OS, melt_rate, is, ie, js, je, &
                                          active_cells, zeroed_cells, clamped_cells)
  type(ocean_state_type), intent(in) :: OS !< Complete ocean state.
  integer, intent(in) :: is, ie, js, je !< Computational-domain bounds.
  real(real64), intent(out) :: melt_rate(is:ie,js:je) !< Positive ice-equivalent melt rate [m s-1].
  integer, intent(out), optional :: active_cells !< Number of locally active floating cells.
  integer, intent(out), optional :: zeroed_cells !< Number of locally zero-valued cells.
  integer, intent(out), optional :: clamped_cells !< Number of locally refreezing cells clamped to zero.

  ! Local variables
  integer :: active_cells_local, clamped_cells_local
  integer :: i, j
  real :: rho_ice_internal !< Configured shelf-ice density [R ~> kg m-3].
  real(real64) :: rho_ice !< Configured shelf-ice density [kg m-3].
  real(real64), allocatable :: basal_mass_flux(:,:) !< Signed basal mass flux [kg m-2 s-1].
  real(real64), allocatable :: basal_heat_flux(:,:) !< Basal heat flux [W m-2].
  real(real64), allocatable :: basal_salt_flux(:,:) !< Basal salt flux [kg m-2 s-1].
  real(real64), allocatable :: interface_temperature(:,:) !< Interface temperature [degC].

  allocate(basal_mass_flux(is:ie,js:je), basal_heat_flux(is:ie,js:je), &
           basal_salt_flux(is:ie,js:je), interface_temperature(is:ie,js:je))
  call query_icesheet_thermodynamic_forcing(OS, basal_mass_flux, basal_heat_flux, &
       basal_salt_flux, interface_temperature, is, ie, js, je, active_cells_local)
  call ice_shelf_query(OS%Ice_shelf_CSp, OS%grid, density_ice=rho_ice_internal)
  rho_ice = real(rho_ice_internal * OS%US%R_to_kg_m3, real64)
  if ((.not. ieee_is_finite(rho_ice)) .or. (rho_ice <= 0.0_real64)) &
    call MOM_error(FATAL, &
      "mom_ocean_model_nuopc.F90, query_icesheet_basal_melt_rate: invalid configured ice density.")

  melt_rate(:,:) = 0.0_real64
  clamped_cells_local = 0
  do j=js,je ; do i=is,ie
    if (basal_mass_flux(i,j) > 0.0_real64) then
      melt_rate(i,j) = basal_mass_flux(i,j) / rho_ice
    elseif (basal_mass_flux(i,j) < 0.0_real64) then
      clamped_cells_local = clamped_cells_local + 1
    endif
  enddo ; enddo

  if (present(active_cells)) active_cells = active_cells_local
  if (present(zeroed_cells)) zeroed_cells = ((ie - is + 1) * (je - js + 1)) - count(melt_rate > 0.0_real64)
  if (present(clamped_cells)) clamped_cells = clamped_cells_local
  deallocate(basal_mass_flux, basal_heat_flux, basal_salt_flux, interface_temperature)
end subroutine query_icesheet_basal_melt_rate

!> Returns signed floating-only basal thermodynamic fields in coupling units.
subroutine query_icesheet_thermodynamic_forcing(OS, basal_mass_flux, basal_heat_flux, &
                                                basal_salt_flux, interface_temperature, &
                                                is, ie, js, je, active_cells)
  type(ocean_state_type), intent(in) :: OS !< Complete ocean state.
  integer, intent(in) :: is, ie, js, je !< Computational-domain bounds.
  real(real64), intent(out) :: basal_mass_flux(is:ie,js:je) !< Signed ice-loss flux [kg m-2 s-1].
  real(real64), intent(out) :: basal_heat_flux(is:ie,js:je) !< Heat flux positive into ice [W m-2].
  real(real64), intent(out) :: basal_salt_flux(is:ie,js:je) !< Salt flux positive into ocean [kg m-2 s-1].
  real(real64), intent(out) :: interface_temperature(is:ie,js:je) !< Interface temperature [degC].
  integer, intent(out), optional :: active_cells !< Number of locally active floating cells.

  integer :: active_cells_local

  basal_mass_flux(:,:) = 0.0_real64
  basal_heat_flux(:,:) = 0.0_real64
  basal_salt_flux(:,:) = 0.0_real64
  interface_temperature(:,:) = 0.0_real64
  active_cells_local = 0
  if (OS%use_ice_shelf .and. associated(OS%Ice_shelf_CSp)) &
    call query_ice_shelf_thermodynamic_forcing(OS%Ice_shelf_CSp, OS%grid, OS%US, is, ie, js, je, &
         basal_mass_flux, basal_heat_flux, basal_salt_flux, interface_temperature, active_cells_local)
  if (present(active_cells)) active_cells = active_cells_local
end subroutine query_icesheet_thermodynamic_forcing

!> Returns eps_omesh read from param file
real function get_eps_omesh(OS)
  type(ocean_state_type) :: OS
  get_eps_omesh = OS%eps_omesh ; return
end function

end module MOM_ocean_model_nuopc
