function check_termination_condition(m::StellarModel)
    stop = false
    reason = ""
    if m.props.model_number > m.opt.termination.max_model_number
        stop = true
        reason="Reached maximum model number"
    elseif exp(get_value(m.props.lnT[1])) > m.opt.termination.max_center_T
        stop = true
        reason = "Reached maximum central temperature"
    elseif get_value(m.props.xa[1, m.network.xa_index[:H1]]) < m.opt.termination.min_center_X
        stop = true
        reason= "Reached minimum central hydrogen abundance"
    else
        result = extra_check_termination_condition(m, m.extra)
        stop = result[:stop]
        reason = result[:reason]
    end

    if stop
        StellarModels.write_terminal_info(m; now=true)
    end
    return (reason=reason, stop=stop)
end

function check_termination_condition(m::OneZone)
    stop = false
    reason = ""
    if m.props.model_number > m.opt.termination.max_model_number
        stop = true
        reason="Reached maximum model number"
    elseif m.props.T > m.opt.termination.max_center_T
        stop = true
        reason = "Reached maximum central temperature"
    elseif get_value(m.props.xa[1, m.network.xa_index[:H1]]) < m.opt.termination.min_center_X
        stop = true
        reason= "Reached minimum central hydrogen abundance"
    else
        result = extra_check_termination_condition(m, m.extra)
        stop = result[:stop]
        reason = result[:reason]
    end

    if stop
        StellarModels.write_terminal_info(m; now=true)
    end
    return (reason=reason, stop=stop)
end