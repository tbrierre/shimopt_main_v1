function constraints = shimopt_make_constraints(coil_design)
%SHIMOPT_MAKE_CONSTRAINTS builds a structure that calculates some
%normalized constraints and packs them into a structure for the optimizer

    %calculate the current density from the conductor width, conductor
    %spacing, and coil current
    conductors_per_meter = 1 / (coil_design.conductor_spacing_m + ...
                                coil_design.conductor_width_m);
    current_per_conductor = coil_design.conductor_current_a;
    constraints.max_current_density_apm = current_per_conductor * conductors_per_meter;

    %calculate the force on the coil as a function of current through the
    %coil (this is the units of our force matrix, newtons per amp)
    constraints.max_force_npa = coil_design.max_force_n / coil_design.conductor_current_a;

    %calculate the torque on the coil as a function of current through the
    %coil (this is the units of our force matrix, newton-meters per amp)
    constraints.max_torque_nmpa = coil_design.max_torque_nm / coil_design.conductor_current_a;

    %and pass along the desired max inductance from the coil design
    constraints.max_inductance = coil_design.max_inductance_h;

    %and pass along the desired max inductance from the coil design
    constraints.max_mutual_inductance = coil_design.max_mutual_inductance_h;
end

