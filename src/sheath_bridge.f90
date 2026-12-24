!> C interface to the matching-plane part of sheath-model (https://github.com/Nkzono99/sheath-model).
!! Every procedure is a function of its arguments: no MPI, no saved state. The caller keeps the applied state as plain
!! data, so that a checkpoint restores it exactly. SI units except energies and temperatures [eV]; potentials are
!! relative to the undisturbed plasma upstream; normal velocities are positive toward the plane.
module talus_sheath_bridge
  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_char, c_ptr, c_null_char, c_f_pointer, c_associated
  use sheath_model, only: dp, i32, SHEATH_OK, SHEATH_INVALID_ARGUMENT, SHEATH_NO_PHYSICAL_SOLUTION, &
      SHEATH_NUMERICAL_FAILURE, emission_source, maxwellian_emission, maxwellian_electrons, &
      observed_outflow_source, log_energy_edges, plasma_input, sheath_solver, fixed_entry_equilibrium_input, &
      sheath_equilibrium_result, sheath_profile_result, sheath_matching_conditions, evaluate_matching_conditions, &
      matching_states_at, fixed_reservoir_input, fixed_reservoir_solver, fixed_reservoir_matching_iteration, &
      fixed_reservoir_matching_conditions, plane_electron_access_energy_ev, plane_ion_access_energy_ev, &
      plane_electron_escape_threshold_ev, plane_ion_escape_threshold_ev, plane_electron_reflection_threshold_ev, &
      plane_electron_inward_flux_m2_s
  implicit none
  private

  integer, parameter :: table_capacity = 1024
  character(len=5), parameter :: branches(5) = [character(len=5) :: 'A', 'B', 'C', 'B_out', 'B_nw']
  character(len=16), parameter :: closures(0:4) = [character(len=16) :: 'zhao', 'crossflow', 'rarefaction', &
      'finite_column', 'presheath']

  !> Upstream plasma and outer model; the order and types match SheathConfig in outer_sheath.hpp.
  type, bind(c) :: bridge_config
    integer(c_int) :: model, reserved
    real(c_double) :: ion_density_m3, ion_speed_mps, ion_temperature_ev, ion_pressure_factor, ion_mass_kg
    real(c_double) :: electron_density_m3, electron_temperature_ev, electron_drift_mps, electron_mass_kg
    real(c_double) :: column_height_m, upstream_field_floor_v_m, upstream_band_tolerance
  end type bridge_config

  !> Conditions on the matching plane; matches SheathState in outer_sheath.hpp.
  type, bind(c) :: bridge_state
    integer(c_int) :: branch, edge_bins, replaced_bins, reserved
    real(c_double) :: potential_v, field_v_m, path_minimum_v, edge_potential_v
    real(c_double) :: electron_access_ev, electron_barrier_ev, ion_access_ev, ion_barrier_ev
    real(c_double) :: electron_density_m3, electron_temperature_ev, electron_drift_mps
    real(c_double) :: ion_entry_speed_mps, ion_entry_potential_v
    real(c_double) :: electron_flux, replaced_flux, ion_flux
    real(c_double) :: emitted_flux, emitted_escape_flux, emitted_return_flux, current_a_m2
    real(c_double) :: edge_energy_ev(table_capacity + 1), edge_flux(table_capacity)
    real(c_double) :: replaced_energy_ev(table_capacity + 1), replaced_bin_flux(table_capacity)
  end type bridge_state

contains

  !> Bins of a state's energy tables, for a layout check against the C++ declaration.
  integer(c_int) function talus_sheath_table_capacity() bind(c)
    talus_sheath_table_capacity = table_capacity
  end function talus_sheath_table_capacity

  !> Energy edges [eV] of the outflow spectrum; returns the number of bins, or 0 when they do not fit.
  integer(c_int) function talus_sheath_edges(capacity, edges) bind(c)
    integer(c_int), value :: capacity
    real(c_double), intent(out) :: edges(capacity)
    real(dp), allocatable :: values(:)
    values = log_energy_edges()
    talus_sheath_edges = 0
    if (size(values) > capacity) return
    edges(:size(values)) = values
    talus_sheath_edges = size(values) - 1
  end function talus_sheath_edges

  !> Zero-current states for an emitted source at the plane: every root found for zhao, one for the other models.
  !! bins = 0: half-Maxwellian of density and temperature; otherwise the flux [1/(m^2 s)] of each spectrum bin.
  !! order: branch names separated by blanks that the models with one root try in turn (blank: their default);
  !! zhao searches the single branch it names, or all.
  integer(c_int) function talus_sheath_roots(config, bins, flux, density, temperature, order, capacity, states, count, &
      length, message) bind(c) result(status)
    type(bridge_config), intent(in) :: config
    integer(c_int), value :: bins, capacity, length
    real(c_double), intent(in) :: flux(*)
    real(c_double), value :: density, temperature
    character(kind=c_char), intent(in) :: order(*)
    type(bridge_state), intent(out) :: states(capacity)
    integer(c_int), intent(out) :: count
    character(kind=c_char), intent(out) :: message(length)
    type(emission_source) :: source
    type(sheath_solver) :: solver
    type(fixed_entry_equilibrium_input) :: input
    type(sheath_equilibrium_result), allocatable :: roots(:)
    type(sheath_matching_conditions) :: trial
    type(fixed_reservoir_input) :: reservoir
    type(fixed_reservoir_solver) :: closure
    type(fixed_reservoir_matching_iteration) :: iteration
    type(fixed_reservoir_matching_conditions) :: plane
    integer(i32) :: st
    integer :: i
    character(len=1024) :: text, attempt
    character(len=64) :: words

    count = 0
    call make_source(bins, flux, density, temperature, source, st, text)
    if (st == SHEATH_OK) then
      words = from_c(order)
      if (config%model == 0) then
        call make_zhao(config, source, input%plasma, solver)
        if (len_trim(words) > 0) input%branch = trim(words)
        call solver%solve_equilibrium_candidates(input, roots, st, text)
        if (st == SHEATH_OK) then
          do i = 1, size(roots)
            call evaluate_matching_conditions(input, roots(i), trial, st, attempt)
            if (st == SHEATH_OK) call append_zhao(input%plasma, trial, capacity, states, count)
          end do
          st = SHEATH_OK
          if (count == 0) then
            st = SHEATH_NO_PHYSICAL_SOLUTION
            text = 'No zero-current root gives conditions on the plane.'
          end if
        end if
      else
        call make_reservoir(config, source, reservoir, closure)
        if (len_trim(words) == 0) then
          call iteration%initialize(reservoir, closure, st, text)
        else
          call iteration%initialize(reservoir, closure, st, text, initial_order=trim(words))
        end if
        if (st == SHEATH_OK) then
          plane = iteration%conditions()
          call append_fixed(plane, capacity, states, count, st, text)
        end if
      end if
    end if
    call to_c(text, length, message)
    status = st
  end function talus_sheath_roots

  !> The zero-current solution above an emitting surface, seen on a plane at height_m. The source is the half-Maxwellian
  !! that leaves the surface. order: branch names to try in turn (blank: A B C for zhao, the default of the other
  !! models).
  integer(c_int) function talus_sheath_from_wall(config, density, temperature, height_m, order, state, length, message) &
      bind(c) result(status)
    type(bridge_config), intent(in) :: config
    real(c_double), value :: density, temperature, height_m
    character(kind=c_char), intent(in) :: order(*)
    type(bridge_state), intent(out) :: state
    integer(c_int), value :: length
    character(kind=c_char), intent(out) :: message(length)
    type(fixed_reservoir_input) :: reservoir
    type(fixed_reservoir_solver) :: closure
    type(fixed_reservoir_matching_iteration) :: iteration
    type(fixed_reservoir_matching_conditions) :: plane
    type(bridge_state) :: states(1)
    integer(c_int) :: count
    integer(i32) :: st
    character(len=1024) :: text
    character(len=64) :: words

    words = from_c(order)
    if (config%model == 0) then
      call zhao_from_wall(config, maxwellian_emission(density, temperature), height_m, words, state, st, text)
    else
      call make_reservoir(config, maxwellian_emission(density, temperature), reservoir, closure)
      if (len_trim(words) == 0) then
        call iteration%initialize_from_wall(reservoir, closure, height_m, st, text)
      else
        call iteration%initialize_from_wall(reservoir, closure, height_m, st, text, initial_order=trim(words))
      end if
      if (st == SHEATH_OK) then
        plane = iteration%conditions()
        count = 0
        call append_fixed(plane, 1_c_int, states, count, st, text)
        if (st == SHEATH_OK) state = states(1)
      end if
    end if
    call to_c(text, length, message)
    status = st
  end function talus_sheath_from_wall

  !> Outer states whose plane is held at potential_v, with the current left free. crossflow keeps the exterior of the
  !! zero-current state frozen; the other models ignore it (null).
  integer(c_int) function talus_sheath_states_at(config, bins, flux, density, temperature, potential_v, frozen, &
      capacity, states, count, length, message) bind(c) result(status)
    type(bridge_config), intent(in) :: config
    integer(c_int), value :: bins, capacity, length
    real(c_double), intent(in) :: flux(*)
    real(c_double), value :: density, temperature, potential_v
    type(c_ptr), value :: frozen
    type(bridge_state), intent(out) :: states(capacity)
    integer(c_int), intent(out) :: count
    character(kind=c_char), intent(out) :: message(length)
    type(emission_source) :: source
    type(sheath_solver) :: solver
    type(plasma_input) :: plasma
    type(sheath_matching_conditions), allocatable :: zhao(:)
    type(fixed_reservoir_input) :: reservoir
    type(fixed_reservoir_solver) :: closure
    type(fixed_reservoir_matching_conditions), allocatable :: planes(:)
    type(fixed_reservoir_matching_conditions) :: root
    type(bridge_state), pointer :: kept
    integer(i32) :: st
    integer :: i
    character(len=1024) :: text

    count = 0
    call make_source(bins, flux, density, temperature, source, st, text)
    if (st == SHEATH_OK) then
      if (config%model == 0) then
        call make_zhao(config, source, plasma, solver)
        call matching_states_at(plasma, potential_v, zhao, st, text, search=solver%search)
        if (st == SHEATH_OK) then
          do i = 1, size(zhao)
            call append_zhao(plasma, zhao(i), capacity, states, count)
          end do
        end if
      else
        call make_reservoir(config, source, reservoir, closure)
        if (config%model == 1) then
          st = SHEATH_INVALID_ARGUMENT
          text = 'crossflow needs the zero-current state whose exterior is frozen.'
          if (c_associated(frozen)) then
            call c_f_pointer(frozen, kept)
            root%valid = .true.
            root%closure = closures(config%model)
            root%branch = branches(kept%branch)
            root%exterior_inward_energy_edges_ev = kept%edge_energy_ev(:kept%edge_bins + 1)
            root%exterior_inward_flux_m2_s = kept%edge_flux(:kept%edge_bins)
            call matching_states_at(reservoir, closure, potential_v, planes, st, text, frozen=root)
          end if
        else
          call matching_states_at(reservoir, closure, potential_v, planes, st, text)
        end if
        if (st == SHEATH_OK) then
          do i = 1, size(planes)
            call append_fixed(planes(i), capacity, states, count, st, text)
            if (st /= SHEATH_OK) exit
          end do
        end if
      end if
    end if
    call to_c(text, length, message)
    status = st
  end function talus_sheath_states_at

  subroutine make_source(bins, flux, density, temperature, source, status, message)
    integer(c_int), intent(in) :: bins
    real(c_double), intent(in) :: flux(*), density, temperature
    type(emission_source), intent(out) :: source
    integer(i32), intent(out) :: status
    character(len=*), intent(out) :: message
    status = SHEATH_OK
    message = ''
    if (bins > 0) then
      call observed_outflow_source(log_energy_edges(), flux(:bins), source, status, message)
    else
      source = maxwellian_emission(density, temperature)
    end if
  end subroutine make_source

  subroutine make_zhao(config, source, plasma, solver)
    type(bridge_config), intent(in) :: config
    type(emission_source), intent(in) :: source
    type(plasma_input), intent(out) :: plasma
    type(sheath_solver), intent(out) :: solver
    plasma%ion_density_m3 = config%ion_density_m3
    plasma%ion_entry_speed_mps = config%ion_speed_mps
    plasma%ion_temperature_ev = config%ion_temperature_ev
    plasma%ion_pressure_factor = config%ion_pressure_factor
    plasma%ion_mass_kg = config%ion_mass_kg
    plasma%electron_temperature_ev = config%electron_temperature_ev
    plasma%electron_drift_mps = config%electron_drift_mps
    plasma%electron_mass_kg = config%electron_mass_kg
    plasma%emission = source
    solver%search%upstream_field_floor_v_m = config%upstream_field_floor_v_m
    solver%search%upstream_band_tolerance = config%upstream_band_tolerance
  end subroutine make_zhao

  subroutine make_reservoir(config, source, reservoir, closure)
    type(bridge_config), intent(in) :: config
    type(emission_source), intent(in) :: source
    type(fixed_reservoir_input), intent(out) :: reservoir
    type(fixed_reservoir_solver), intent(out) :: closure
    reservoir%electrons = [maxwellian_electrons(config%electron_density_m3, config%electron_temperature_ev, &
        config%electron_drift_mps)]
    reservoir%ion_density_m3 = config%ion_density_m3
    reservoir%ion_entry_speed_mps = config%ion_speed_mps
    reservoir%ion_temperature_ev = config%ion_temperature_ev
    reservoir%ion_pressure_factor = config%ion_pressure_factor
    reservoir%ion_mass_kg = config%ion_mass_kg
    reservoir%electron_mass_kg = config%electron_mass_kg
    reservoir%emission = source
    closure%closure = closures(config%model)
    closure%height_m = config%column_height_m
  end subroutine make_reservoir

  !> Evaluate the surface solution at height_m. The upstream plasma is the same at any height, so only the potential,
  !! the field and the lowest potential above the plane change.
  subroutine zhao_from_wall(config, source, height_m, order, state, status, message)
    type(bridge_config), intent(in) :: config
    type(emission_source), intent(in) :: source
    real(dp), intent(in) :: height_m
    character(len=*), intent(in) :: order
    type(bridge_state), intent(out) :: state
    integer(i32), intent(out) :: status
    character(len=*), intent(out) :: message
    type(sheath_solver) :: solver
    type(fixed_entry_equilibrium_input) :: input
    type(sheath_equilibrium_result), allocatable :: roots(:)
    type(sheath_equilibrium_result) :: root
    type(sheath_profile_result) :: profile
    type(sheath_matching_conditions) :: plane
    type(bridge_state) :: states(1)
    integer(c_int) :: count
    character(len=64) :: words
    integer :: i, k, n
    real(dp) :: weight

    call make_zhao(config, source, input%plasma, solver)
    solver%profile%max_distance_m = max(1.0e4_dp, 2.0_dp*height_m)
    solver%profile%potential_cutoff_v = 1.0e-4_dp
    solver%profile%upstream_band_margin = 0.005_dp
    call solver%solve_equilibrium_candidates(input, roots, status, message)
    if (status /= SHEATH_OK) return
    words = order
    if (len_trim(words) == 0) words = 'A B C'
    n = 0
    do k = 1, len_trim(words)
      do i = size(roots), 1, -1
        if (n == 0 .and. words(k:k) == roots(i)%branch) root = roots(i)
      end do
      if (root%valid) n = 1
    end do
    if (n == 0) then
      status = SHEATH_NO_PHYSICAL_SOLUTION
      message = 'No zero-current solution of Type '//trim(words)//' above the surface.'
      return
    end if
    call solver%build_profile(input, root, profile, status, message)
    if (status /= SHEATH_OK) return
    call evaluate_matching_conditions(input, root, plane, status, message)
    if (status /= SHEATH_OK) return
    n = size(profile%z_m)
    if (height_m >= profile%z_m(n)) then
      plane%plane_potential_v = 0.0_dp
      plane%plane_field_v_m = 0.0_dp
    else
      i = 1
      do while (profile%z_m(i + 1) < height_m)
        i = i + 1
      end do
      weight = (height_m - profile%z_m(i))/(profile%z_m(i + 1) - profile%z_m(i))
      plane%plane_potential_v = profile%potential_v(i) + weight*(profile%potential_v(i + 1) - profile%potential_v(i))
      plane%plane_field_v_m = profile%electric_field_v_m(i) + &
          weight*(profile%electric_field_v_m(i + 1) - profile%electric_field_v_m(i))
    end if
    if (.not. (plane%branch == 'A' .and. profile%turning_height_m > height_m)) then
      plane%branch = merge('B', 'C', plane%plane_potential_v > 0.0_dp)
      plane%electron_path_minimum_v = 0.0_dp
    end if
    count = 0
    call append_zhao(input%plasma, plane, 1_c_int, states, count)
    state = states(1)
  end subroutine zhao_from_wall

  subroutine append_zhao(plasma, plane, capacity, states, count)
    type(plasma_input), intent(in) :: plasma
    type(sheath_matching_conditions), intent(in) :: plane
    integer(c_int), intent(in) :: capacity
    type(bridge_state), intent(inout) :: states(capacity)
    integer(c_int), intent(inout) :: count
    real(dp) :: phi
    if (count >= capacity) return
    count = count + 1
    phi = plane%plane_potential_v
    associate (s => states(count))
      s%branch = branch_code(plane%branch)
      s%edge_bins = 0
      s%replaced_bins = 0
      s%reserved = 0
      s%edge_energy_ev = 0.0_dp
      s%edge_flux = 0.0_dp
      s%replaced_energy_ev = 0.0_dp
      s%replaced_bin_flux = 0.0_dp
      s%potential_v = phi
      s%field_v_m = plane%plane_field_v_m
      s%path_minimum_v = plane%electron_path_minimum_v
      s%edge_potential_v = 0.0_dp
      s%electron_access_ev = plane_electron_access_energy_ev(plane, phi)
      s%electron_barrier_ev = plane_electron_escape_threshold_ev(plane, phi)
      s%ion_access_ev = plane_ion_access_energy_ev(plane, phi)
      s%ion_barrier_ev = plane_ion_escape_threshold_ev(plane, phi)
      s%electron_density_m3 = plane%electron_reservoir_density_m3
      s%electron_temperature_ev = plane%electron_temperature_ev
      s%electron_drift_mps = plane%electron_drift_mps
      s%ion_entry_speed_mps = plane%ion_entry_speed_mps
      s%ion_entry_potential_v = 0.0_dp
      s%electron_flux = plane_electron_inward_flux_m2_s(plane, phi, plasma%electron_mass_kg)
      s%replaced_flux = 0.0_dp
      s%ion_flux = plane%ion_inward_flux_m2_s
      s%emitted_flux = plane%emitted_outward_flux_m2_s
      s%emitted_escape_flux = plane%emitted_escape_flux_m2_s
      s%emitted_return_flux = plane%emitted_return_flux_m2_s
      s%current_a_m2 = plane%net_current_a_m2
    end associate
  end subroutine append_zhao

  subroutine append_fixed(plane, capacity, states, count, status, message)
    type(fixed_reservoir_matching_conditions), intent(in) :: plane
    integer(c_int), intent(in) :: capacity
    type(bridge_state), intent(inout) :: states(capacity)
    integer(c_int), intent(inout) :: count
    integer(i32), intent(out) :: status
    character(len=*), intent(out) :: message
    integer :: edge_bins, replaced_bins
    real(dp) :: phi
    status = SHEATH_OK
    message = ''
    if (count >= capacity) return
    edge_bins = 0
    replaced_bins = 0
    if (allocated(plane%exterior_inward_flux_m2_s)) edge_bins = size(plane%exterior_inward_flux_m2_s)
    if (allocated(plane%replaced_return_flux_m2_s)) replaced_bins = size(plane%replaced_return_flux_m2_s)
    if (max(edge_bins, replaced_bins) > table_capacity) then
      status = SHEATH_NUMERICAL_FAILURE
      message = 'An energy table of the outer model exceeds the capacity of the interface.'
      return
    end if
    count = count + 1
    phi = plane%plane_potential_v
    associate (s => states(count))
      s%branch = branch_code(plane%branch)
      s%edge_bins = edge_bins
      s%replaced_bins = replaced_bins
      s%reserved = 0
      s%edge_energy_ev = 0.0_dp
      s%edge_flux = 0.0_dp
      s%replaced_energy_ev = 0.0_dp
      s%replaced_bin_flux = 0.0_dp
      s%edge_potential_v = 0.0_dp
      if (edge_bins > 0) then
        s%edge_energy_ev(:edge_bins + 1) = plane%exterior_inward_energy_edges_ev
        s%edge_flux(:edge_bins) = plane%exterior_inward_flux_m2_s
        s%edge_potential_v = -plane%exterior_inward_energy_edges_ev(1)
      end if
      if (trim(plane%closure) == 'rarefaction') s%edge_potential_v = plane%ion_entry_potential_v
      s%replaced_flux = 0.0_dp
      if (replaced_bins > 0) then
        s%replaced_energy_ev(:replaced_bins + 1) = plane%replaced_return_energy_edges_ev
        s%replaced_bin_flux(:replaced_bins) = plane%replaced_return_flux_m2_s
        s%replaced_flux = sum(plane%replaced_return_flux_m2_s)
      end if
      s%potential_v = phi
      s%field_v_m = plane%plane_field_v_m
      s%path_minimum_v = plane%electron_path_minimum_v
      s%electron_access_ev = plane_electron_access_energy_ev(plane, phi)
      ! Above the reflection threshold an electron escapes or, in presheath, is replaced in the outer region.
      s%electron_barrier_ev = plane_electron_reflection_threshold_ev(plane, phi)
      s%ion_access_ev = plane_ion_access_energy_ev(plane, phi)
      s%ion_barrier_ev = plane_ion_escape_threshold_ev(plane, phi)
      s%electron_density_m3 = plane%electrons(1)%density_m3
      s%electron_temperature_ev = plane%electrons(1)%temperature_ev
      s%electron_drift_mps = plane%electrons(1)%drift_mps
      s%ion_entry_speed_mps = plane%ion_entry_speed_mps
      s%ion_entry_potential_v = plane%ion_entry_potential_v
      s%electron_flux = plane_electron_inward_flux_m2_s(plane, phi, 0.0_dp)
      s%ion_flux = plane%ion_inward_flux_m2_s
      s%emitted_flux = plane%emitted_outward_flux_m2_s
      s%emitted_escape_flux = plane%emitted_escape_flux_m2_s
      s%emitted_return_flux = plane%emitted_return_flux_m2_s
      s%current_a_m2 = plane%net_current_a_m2
    end associate
  end subroutine append_fixed

  pure integer function branch_code(name) result(code)
    character(len=*), intent(in) :: name
    integer :: i
    code = 0
    do i = 1, size(branches)
      if (trim(branches(i)) == trim(name)) code = i
    end do
  end function branch_code

  pure function from_c(text) result(value)
    character(kind=c_char), intent(in) :: text(*)
    character(len=64) :: value
    integer :: i
    value = ''
    do i = 1, len(value)
      if (text(i) == c_null_char) return
      value(i:i) = text(i)
    end do
  end function from_c

  pure subroutine to_c(text, length, message)
    character(len=*), intent(in) :: text
    integer(c_int), intent(in) :: length
    character(kind=c_char), intent(out) :: message(length)
    integer :: i, n
    n = min(len_trim(text), int(length) - 1)
    do i = 1, n
      message(i) = text(i:i)
    end do
    message(n + 1:) = c_null_char
  end subroutine to_c
end module talus_sheath_bridge
