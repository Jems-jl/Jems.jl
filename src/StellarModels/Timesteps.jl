"""
    get_dt_next(sm)

Compute the next stellar timestep from changes in surface radius, temperature,
and central hydrogen abundance, subject to the configured timestep growth and
reduction limits.
"""
function get_dt_next(sm::StellarModel)
    dt_next = sm.props.dt

    radius = exp(get_value(sm.props.lnr[sm.props.nz]))
    old_radius = exp(get_value(sm.prv_step_props.lnr[sm.prv_step_props.nz]))
    delta_radius = abs(radius - old_radius) / radius

    temperature = exp(get_value(sm.props.lnT[sm.props.nz]))
    old_temperature = exp(get_value(sm.prv_step_props.lnT[sm.prv_step_props.nz]))
    delta_temperature = abs(temperature - old_temperature) / temperature

    hydrogen = get_value(sm.props.xa[1, sm.network.xa_index[:H1]])
    old_hydrogen = get_value(sm.prv_step_props.xa[1, sm.network.xa_index[:H1]])
    delta_hydrogen = abs(hydrogen - old_hydrogen)

    dt_radius = dt_next * sm.opt.timestep.delta_R_limit / delta_radius
    dt_temperature = dt_next * sm.opt.timestep.delta_Tc_limit / delta_temperature
    dt_hydrogen = dt_next * sm.opt.timestep.delta_Xc_limit / delta_hydrogen
    minimum_dt = dt_next * sm.opt.timestep.dt_max_decrease
    extra_dt = extra_get_dt_next(sm, sm.extra)
    proposed_dt = min(sm.opt.timestep.dt_max_increase * dt_next,
                      dt_radius, dt_temperature, dt_hydrogen, extra_dt)
    return max(proposed_dt, minimum_dt)
end

"""
    get_dt_next(oz)

Compute the next one-zone timestep from the change in hydrogen abundance and
the configured timestep growth limits.
"""
function get_dt_next(oz::OneZone)
    dt_next = oz.props.dt
    X = get_value(oz.props.xa[oz.network.xa_index[:H1]])
    Xold = get_value(oz.prv_step_props.xa[oz.network.xa_index[:H1]])
    dt_nextX = dt_next * oz.opt.timestep.delta_Xc_limit / abs(X - Xold)
    minimum_dt = dt_next * oz.opt.timestep.dt_max_decrease
    extra_dt = extra_get_dt_next(oz, oz.extra)
    proposed_dt = min(oz.opt.timestep.dt_max_increase * dt_next, dt_nextX, extra_dt)
    return max(proposed_dt, minimum_dt)
end