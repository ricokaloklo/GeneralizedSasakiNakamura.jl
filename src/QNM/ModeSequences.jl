"""
    qnm_sequence(spins, s, l, m, n, branch=ordinary; guess=nothing, kwargs...)
    qnm_sequence(mode::QNMMode, spins; guess=nothing, kwargs...)

Use [`qnm_frequency`](@ref) at the first requested spin, with `guess` if
supplied. Continue from the accepted root to each subsequent spin on the same
segment using adaptive steps. Return one `LeaverResult` per requested spin,
through the first non-accepted result. Other keywords are those of
[`qnm_frequency`](@ref).

Overtone identity depends on the starting root and local continuation. There
is no guarantee that the roots belong to the requested overtone, even when
their status is `:accepted`.
"""
function qnm_sequence(spins, s::Integer, l::Integer, m::Integer, n::Integer,
        branch=ordinary; guess=nothing, segment=0, kwargs...)
    mode = _qnm_flat_mode(s, l, m, n, branch)
    start(spin, seed, selected_segment) = qnm_frequency(spin, s, l, m, n, branch;
        guess=seed, segment=selected_segment, kwargs...)
    return _qnm_sequence(mode, spins, start; guess, segment, kwargs...)
end

function qnm_sequence(mode::QNMMode, spins; guess=nothing, segment=0, kwargs...)
    start(spin, seed, selected_segment) = qnm_frequency(mode, spin;
        guess=seed, segment=selected_segment, kwargs...)
    return _qnm_sequence(mode, spins, start; guess, segment, kwargs...)
end

function _qnm_sequence(mode::QNMMode, spins, start; guess, segment, kwargs...)
    results = LeaverResult[]
    for spin in spins
        result = if isempty(results)
            start(spin, guess, segment)
        else
            previous = results[end]
            _working_type(spin, nothing)
            if spin == previous.a
                previous
            else
                selected_segment = _qnm_root_segment(previous)
                anchor = _qnm_sequence_anchor(previous)
                anchor === nothing ? start(spin, nothing, selected_segment) :
                    _qnm_frequency(mode, spin, anchor; segment=selected_segment, kwargs...)
            end
        end
        push!(results, result)
        result.status == :accepted || break
    end
    return results
end

function _qnm_sequence_anchor(previous::LeaverResult)
    # The endpoint frequencies themselves can be shared by multiple overtones.
    previous.stop_reason == :exact_algebraically_special_endpoint && return nothing
    abs(previous.a) < 1 && return previous
    anchor = get(previous.provenance, :sequence_anchor, nothing)
    return anchor === nothing ? nothing : merge(anchor, (a=copysign(anchor.a, previous.a),))
end
