#####################################################################################
# Surya / NLR — refactored by C. Barrows
# Parses EGRET JSON into structured Julia data for direct PSY system construction.
# Replaces egret_json_to_csv.jl — no CSV output.
#####################################################################################

#####################################################################################
# Fuel / unit-type string normalization dicts
#####################################################################################
fuel_mapping = Dict(
    "Coal"              => "Coal",
    "Hydro"             => "Hydro",
    "NG"                => "NG",
    "Nuclear"           => "Nuclear",
    "Oil"               => "Oil",
    "Solar"             => "Solar",
    "Wind"              => "Wind",
    "Sync_Cond"         => "Sync_Cond",
    "PrimarySource.HYDRO"   => "Hydro",
    "PrimarySource.COAL"    => "Coal",
    "PrimarySource.GAS"     => "NG",
    "PrimarySource.SOLAR"   => "Solar",
    "PrimarySource.NUCLEAR" => "Nuclear",
    "PrimarySource.OIL"     => "Oil",
    "PrimarySource.WIND"    => "Wind",
)

fuel_pm_mapping = Dict(
    "PrimarySource.HYDRO"   => "HYDRO",
    "PrimarySource.COAL"    => "STEAM",
    "PrimarySource.GAS"     => "CC",
    "PrimarySource.SOLAR"   => "PV",
    "PrimarySource.NUCLEAR" => "NUCLEAR",
    "PrimarySource.OIL"     => "CT",
    "PrimarySource.WIND"    => "WIND",
    "Coal"      => "STEAM",
    "Hydro"     => "HYDRO",
    "NG"        => "CC",
    "Nuclear"   => "NUCLEAR",
    "Oil"       => "CT",
    "Solar"     => "PV",
    "Wind"      => "WIND",
    "Sync_Cond" => "SYNC_COND",
)

#####################################################################################
# Utility helpers
#####################################################################################

# Resolve a generator bus field to a single bus name.
# Handles plain strings and distributed_bus dicts (picks highest participation factor).
function _resolve_bus(bus_field)
    if bus_field isa AbstractString
        return bus_field
    elseif bus_field isa AbstractDict
        values_dict = get(bus_field, "values", nothing)
        if values_dict isa AbstractDict && !isempty(values_dict)
            return string(argmax(Dict(k => Float64(v) for (k, v) in values_dict)))
        end
    end
    return nothing
end

# Resolve fuel string against a mapping dict with prefix-matching fallback.
# Caches new entries in the dict.
function _resolve_fuel!(mapping::Dict{String,String}, fuel::String, default::String)
    haskey(mapping, fuel) && return mapping[fuel]
    for sep in ('_', ' ')
        prefix = split(fuel, sep; limit=2)[1]
        if prefix != fuel && haskey(mapping, prefix)
            @info "Mapping unknown fuel \"$fuel\" → \"$(mapping[prefix])\" via prefix \"$prefix\"."
            mapping[fuel] = mapping[prefix]
            return mapping[fuel]
        end
    end
    @warn "Could not resolve fuel \"$fuel\"; using default \"$default\"."
    mapping[fuel] = default
    return default
end

# Return a scalar or max-of-time-series from a p_load/q_load field.
function _load_max(load_dict::Vector{Any}, key::String)
    vals = get.(load_dict, key, nothing)
    sum = 0.0
    for val in vals
         if val isa Number
            sum += Float64(val)
        elseif val isa AbstractDict
            sum += maximum(Float64.(get(val, "values", [0.0])))
        else
            sum+=0.0
        end
    end
    return sum
end

_to_datetime(ts::Dates.AbstractDateTime) = ts

function _to_datetime(ts::Real)
    # Handle both seconds (10-digit, ~1e9) and milliseconds (13-digit, ~1e12) just in case
    secs = abs(ts) > 1e11 ? ts / 1000.0 : Float64(ts)
    return Dates.unix2datetime(secs)
end

"""
Expand a 12-month (climatological) or 12N-month (multi-year) EGRET time-series dict
onto `ts` using exact calendar `(year, month)` matching.
"""
function _fill_monthly_timeseries(p_max_raw::AbstractDict, timestamps::AbstractVector)
    monthly_vals = Float64.(get(p_max_raw, "values", Float64[]))
    dts = _to_datetime.(timestamps)
    ym_pairs = unique((Dates.year(dt), Dates.month(dt)) for dt in dts)

    if length(monthly_vals) == length(ym_pairs)
        ym_to_val = Dict(ym => val for (ym, val) in zip(ym_pairs, monthly_vals))
        return [ym_to_val[(Dates.year(dt), Dates.month(dt))] for dt in dts]
    elseif length(monthly_vals) == 12
        # Climatological 12-month profile repeated across all weather years in `timestamps`
        return [monthly_vals[Dates.month(dt)] for dt in dts]
    else
        @warn "Expected $(length(ym_pairs)) (or 12) monthly values for p_max but got $(length(monthly_vals)). Returning zero time series."
        return zeros(Float64, length(timestamps))
    end
end

"""
Expand a timestamped piecewise-constant (zero-order hold) or monthly EGRET time-series dict
onto `ts`.
"""
function _fill_timestamped_timeseries(
    ts_dict::AbstractDict,
    ts::AbstractVector;
    default_val::Float64 = 0.0,
    pre_first_default::Bool = false
)
    vals = Float64.(get(ts_dict, "values", Float64[]))

    raw_times = nothing
    for key in ("timestamps", "times", "time_keys", "dt")
        if haskey(ts_dict, key) && !isnothing(ts_dict[key])
            raw_times = ts_dict[key]
            break
        end
    end

    isempty(vals) && return fill(default_val, length(ts))
    length(vals) == length(ts) && return vals

    # Piecewise-constant step interpolation ("persistent_time_series")
    if !isnothing(raw_times) && length(raw_times) == length(vals)
        dts = _to_datetime.(ts)
        bp_dts = _to_datetime.(raw_times)

        if !issorted(bp_dts)
            perm = sortperm(bp_dts)
            bp_dts = bp_dts[perm]
            vals = vals[perm]
        end

        out = Vector{Float64}(undef, length(dts))
        for (i, dt) in enumerate(dts)
            idx = searchsortedlast(bp_dts, dt)
            if idx == 0
                out[i] = pre_first_default ? default_val : vals[1]
            else
                out[i] = vals[idx]
            end
        end
        return out
    end

    # Monthly values without explicit timestamps (e.g., 12 or 12N seasonal profiles)
    if length(vals) % 12 == 0 && length(vals) < length(ts)
        return _fill_monthly_timeseries(ts_dict, ts)
    end

    @warn "Could not align time series of length $(length(vals)) to $(length(ts)) timestamps. Returning constant $(maximum(vals))."
    return fill(maximum(vals), length(ts))
end

isjson(path::String) = endswith(path, ".json") || endswith(path, ".json.gz")
json_parsing_kwargs = (allownan = true, ninf = "-Inf", inf = "Inf", nan = "NaN")

function parse_json_file(path::String)
    if endswith(path, ".json.gz")
        GZip.open(path, "r") do io
            JSON.parse(read(io);json_parsing_kwargs...)
        end
    else
        JSON.parsefile(path;json_parsing_kwargs...)
    end
end
#####################################################################################
# Extract timestamps from an EGRET system dict
#####################################################################################
function _parse_timestamps(system_dict::AbstractDict; ds_ts=nothing)
    if ds_ts !== nothing
        @info "Using timestamps from associated HDF5 time series dataset."
        return Dates.unix2datetime.(ds_ts[:])
    end

    if !haskey(system_dict, "time_keys") || isempty(system_dict["time_keys"])
        @warn "No 'time_keys' found in EGRET JSON system dictionary. Returning empty timestamp vector."
        return Dates.DateTime[]
    end

    time_keys = system_dict["time_keys"]
    date_format = Dates.DateFormat("Y-m-d H:M")
    try
        return Dates.DateTime.(time_keys, date_format)
    catch
        n = length(time_keys)
        @warn "System timestamps in EGRET JSON are not formatted correctly. Assuming default hourly timestamps."
        start = Dates.DateTime("2024-01-01", Dates.DateFormat("Y-m-d"))
        return collect(StepRange(start, Dates.Hour(1), start + Dates.Hour(n - 1)))
    end
end

#####################################################################################
# Parse EGRET Bus elements → Vector of NamedTuples + mapping dicts
#####################################################################################
function _parse_buses(components::DICT, loads::AbstractDict, elements::AbstractDict;
                      shunt::Union{Nothing, AbstractDict} = nothing, ds_uid = nothing,
                      ds_values = nothing) where {DICT <: AbstractDict}

    # Ensure every bus has an integer id
    if !all(haskey.(values(components), "id"))
        for (bus_key, bus) in components
            bus["id"] = parse(Int, filter(isdigit, bus_key))
        end
    end

    comp_names = collect(keys(components))

    # Build bus_type vector (may not be in JSON)
    if !haskey(first(values(components)), "matpower_bustype")
        gens_dict  = get(elements, "generator", Dict())
        loads_dict = get(elements, "load",      Dict())
        bus_types  = String[]
        for (i, bus_name) in enumerate(comp_names)
            load_idx = findfirst(get.(values(loads_dict), "bus", nothing) .== bus_name)
            gen_idx  = findfirst(get.(values(gens_dict),  "bus", nothing) .== bus_name)
            t = if i == 1
                "ref"
            elseif isnothing(load_idx) && isnothing(gen_idx)
                "PQ"
            else
                "PQ"
            end
            push!(bus_types, t)
        end
        for (bus_name, t) in zip(comp_names, bus_types)
            components[bus_name]["matpower_bustype"] = t
        end
    end

    # Map load bus → load record
    load_ts_flag = 0
    bus_mw_load  = Dict{String, Float64}()
    bus_mvar_load = Dict{String, Float64}()
    bus_load_ts  = Dict{String, Dict{String, Any}}()  # bus_name => raw load dict (if time-series)
    bus_load_ids = Dict{String, Vector{String}}() 
    q_available  = all(haskey.(values(loads), "q_load"))

    for bus_name in comp_names
        idx = findall(get.(values(loads), "bus", nothing) .== bus_name)
        if !isnothing(idx)
            load_rec = collect(values(loads))[idx]
            bus_mw_load[bus_name]  = _load_max(load_rec, "p_load")
            bus_mvar_load[bus_name] = q_available ? _load_max(load_rec, "q_load") : 0.0
            bus_load_ids[bus_name] = get.(load_rec,"id","9999")
            p_load_vals = get.(load_rec, "p_load", nothing)
            temp_dict = Dict{String, Any}()
            for (p_load_val, id) in zip(p_load_vals, get.(load_rec,"id","9999"))
                if p_load_val isa AbstractDict
                    if haskey(p_load_val, "time_series_uid") && ds_uid !== nothing
                         uid = p_load_val["time_series_uid"]
                         if uid in ds_uid[:]
                            @info "Load at Bus \"$bus_name\" with ID \"$id\" has a time series UID that is a match in h5 file. Attaching raw load dict for potential time series processing."
                            ts_values = get_chunk(ds_uid, ds_values, uid)*Float64(get(p_load_val, "scale_factor", 1.0))
                            temp_dict[id] = ts_values
                        else
                            @warn "Load at Bus \"$bus_name\" with ID \"$id\" has a time series UID that doesn't match the HDF5 dataset UID. This load will be skipped for time series attachment."
                            temp_dict[id] = 0.0
                        end
                    end
                    load_ts_flag += 1
                else
                    temp_dict[id] = p_load_val
                end
            end
            bus_load_ts[bus_name] = temp_dict
        else
            bus_mw_load[bus_name]  = 0.0
            bus_mvar_load[bus_name] = 0.0
        end
    end

    # Build per-bus named tuples
    buses = map(comp_names) do bus_name
        bus = components[bus_name]
        shunt_b = 0.0
        if shunt !== nothing && haskey(shunt, bus_name)
            shunt_b = Float64(get(shunt[bus_name], "bs", 0.0))
        end
        (
            number     = Int(get(bus, "id", 0)),
            name       = bus_name,
            bustype    = string(get(bus, "matpower_bustype", "PQ")),
            angle_deg  = Float64(get(bus, "va", 0.0)),
            magnitude  = Float64(get(bus, "vm", 1.0)),
            base_voltage = Float64(get(bus, "base_kv", 100.0)),
            area_name  = let a = get(bus, "area", nothing); isnothing(a) ? nothing : string(a) end,
            zone_name  = let z = get(bus, "zone", nothing); isnothing(z) ? nothing : string(z) end,
            mw_load    = bus_mw_load[bus_name],
            mvar_load  = bus_mvar_load[bus_name],
            shunt_b    = shunt_b,
            shunt_g    = 0.0,
            load_ts    = get(bus_load_ts, bus_name, nothing),  # raw load dict or nothing
            load_ids   = get(bus_load_ids, bus_name, nothing),  # Vector{String} or nothing
        )
    end

    # Area → bus names mapping
    area_bus_mapping = Dict{String, Vector{String}}()
    for bus in buses
        area = something(bus.area_name, "None")
        push!(get!(area_bus_mapping, area, String[]), bus.name)
    end

    # Zone → bus names mapping
    zone_bus_mapping = Dict{String, Vector{String}}()
    for bus in buses
        zone = something(bus.zone_name, "None")
        push!(get!(zone_bus_mapping, zone, String[]), bus.name)
    end

    # Bus name → integer id
    bus_name_to_id = Dict{String, Int}(b.name => b.number for b in buses)

    @info "Successfully parsed buses in the JSON."
    return buses, bus_name_to_id, area_bus_mapping, zone_bus_mapping, load_ts_flag > 0
end

#####################################################################################
# Parse EGRET Branch elements → Vector of NamedTuples
#####################################################################################
function _parse_branches(components::DICT) where {DICT <: AbstractDict}
    branches = map(collect(pairs(components))) do (branch_name, branch)
        tap = get(branch, "transformer_tap_ratio", nothing)
        tap_val = (tap isa Number && tap != 0) ? Float64(tap) : 0.0
        (
            name         = branch_name,
            from_bus     = string(get(branch, "from_bus", "")),
            to_bus       = string(get(branch, "to_bus", "")),
            r            = Float64(get(branch, "resistance", 0.0)),
            x            = Float64(get(branch, "reactance", 0.001)),
            b            = Float64(get(branch, "charging_susceptance", 0.0)),
            rating_mva   = something(get(branch, "rating_long_term", nothing), 0.0) isa Number ?
                            Float64(something(get(branch, "rating_long_term", nothing), 0.0)) :
                            minimum(Float64.(something.(get(get(branch, "rating_long_term", Dict()), "values", [0.0]),0.0))),
            tap          = tap_val,
            angle_shift  = Float64(get(branch, "transformer_phase_shift", 0.0)),
            in_service   = Bool(get(branch, "in_service", true)),
        )
    end
    @info "Successfully parsed branches in the JSON."
    return branches
end

#####################################################################################
# Parse heat-rate / fuel-cost curve from an EGRET generator component
# Returns Vector of (x_mw, y_mmbtu_per_hr) named tuples, or empty if not available.
#####################################################################################
function _parse_heat_rate_points(comp_fields::AbstractDict, p_max_mw::Float64)
    fuel_dict_key = haskey(comp_fields, "p_fuel") ? "p_fuel" :
                    haskey(comp_fields, "p_cost") ? "p_cost" : nothing
    isnothing(fuel_dict_key) && return NamedTuple{(:x, :y), Tuple{Float64, Float64}}[]

    fuel_dict = get(comp_fields, fuel_dict_key, nothing)
    (isnothing(fuel_dict) || fuel_dict == "None") && return NamedTuple{(:x, :y), Tuple{Float64, Float64}}[]

    raw_vals = get(fuel_dict, "values", nothing)
    isnothing(raw_vals) && return NamedTuple{(:x, :y), Tuple{Float64, Float64}}[]

    points = NamedTuple{(:x, :y), Tuple{Float64, Float64}}[]
    for v in raw_vals
        x = Float64(v[1])
        y = Float64(v[2])
        isfinite(x) && isfinite(y) && push!(points, (x=x, y=y))
    end
    return points
end

#####################################################################################
# Parse EGRET startup fuel/cost data
# Returns (cold_heat, warm_heat, hot_heat) in MMBTU, and (cold_time, warm_time, hot_time) in hr.
#####################################################################################
function _parse_startup(comp_fields::AbstractDict)
    key = haskey(comp_fields, "startup_fuel") ? "startup_fuel" :
          haskey(comp_fields, "startup_cost") ? "startup_cost" : nothing
    zero_val = (cold_heat=0.0, warm_heat=0.0, hot_heat=0.0,
                cold_time=0.0, warm_time=0.0, hot_time=0.0)
    isnothing(key) && return zero_val

    sd = get(comp_fields, key, nothing)
    (isnothing(sd) || sd == "None") && return zero_val

    # lookup_dict: 1=cold, 2=warm, 3=hot
    function _safe_get(arr, i, j)
        try; Float64(arr[i][j]); catch; 0.0; end
    end

    return (
        cold_time = _safe_get(sd, 1, 1),
        cold_heat = _safe_get(sd, 1, 2),
        warm_time = _safe_get(sd, 2, 1),
        warm_heat = _safe_get(sd, 2, 2),
        hot_time  = _safe_get(sd, 3, 1),
        hot_heat  = _safe_get(sd, 3, 2),
    )
end

#####################################################################################
# Parse EGRET Generator elements → Vector of NamedTuples
#####################################################################################
#=
function _parse_generators(components::DICT, bus_name_to_id::Dict,
                            area_bus_mapping::Dict, zone_bus_mapping::Dict,
                            base_MVA::Float64; ds_uid = nothing,
                            ds_values = nothing, ts::AbstractVector) where {DICT <: AbstractDict}

    # ── Ensure unit_type is present ──────────────────────────────────────────────
    if !all(haskey.(values(components), "unit_type"))
        for (comp_name, comp_fields) in components
            fuel = get(comp_fields, "fuel", nothing)
            if fuel !== nothing
                comp_fields["unit_type"] = _resolve_fuel!(fuel_pm_mapping, string(fuel), "THERMAL")
            end
        end
    end

    # ── Normalize fuel / unit_type strings ───────────────────────────────────────
    for (comp_name, comp_fields) in components
        fuel = get(comp_fields, "fuel", nothing)
        if fuel !== nothing
            comp_fields["fuel"] = _resolve_fuel!(fuel_mapping, string(fuel), string(fuel))
        end
        if !haskey(comp_fields, "unit_type")
            raw_fuel = string(get(comp_fields, "fuel", "THERMAL"))
            comp_fields["unit_type"] = _resolve_fuel!(fuel_pm_mapping, raw_fuel, "THERMAL")
        end
    end

    gen_ts_flag = false
    num_ts = length(ts)  
    generators = map(collect(pairs(components))) do (gen_name, comp_fields)
        # ── p_max / p_min ────────────────────────────────────────────────────────
        p_max_raw = get(comp_fields, "p_max", 0.0)
        # TODO: Ideally, we want to represent individual units (based on the distributed bus factor)
        # in RA analysis (because it matters). For now, I will just all the time_series_uid associated with a 
        # generator and take the sum. This is a bit hacky but it allows us to leverage the time series data in the HDF5 without needing to 
        # restructure the JSON or PSY system construction logic.
        if p_max_raw isa AbstractDict
            raw_vals = get(p_max_raw, "values", nothing)
            if haskey(p_max_raw, "time_series_uid") && ds_uid !== nothing
                uid = p_max_raw["time_series_uid"]
                if uid isa Vector
                    @info "Generator \"$gen_name\" has multiple time series UIDs. Attempting to attach time series data from HDF5 based on matching UIDs and summing values if multiple matches are found."
                    p_max_ts = nothing
                    p_max_mw = 0.0
                    for (individual_uid, individual_sf) in zip(uid, p_max_raw["scale_factor"])
                        if individual_uid in ds_uid[:]
                            @info "Attaching time series data from HDF5 to generator \"$gen_name\" based on matching UID: $individual_uid."
                            ts_values = get_chunk(ds_uid, ds_values, individual_uid)
                            p_max_mw += Float64(individual_sf)  
                            p_max_ts = isnothing(p_max_ts) ? Dict("values" => ts_values * individual_sf) :
                                        Dict("values" => (p_max_ts["values"] .+ ts_values * individual_sf))
                        else
                            @warn "Generator \"$gen_name\" has a time series UID ($individual_uid) that doesn't match the HDF5 dataset UID. This UID will be skipped for time series attachment."
                        end
                    end
                else
                    if uid in ds_uid[:]
                        @info "Attaching time series data from HDF5 to generator \"$gen_name\" based on matching UID."
                        p_max_ts = Dict("values" => get_chunk(ds_uid, ds_values, uid) * Float64(p_max_raw["scale_factor"]))
                        p_max_mw = Float64(p_max_raw["scale_factor"]) == 1.0 ? haskey(p_max_raw, "reference_value") ? Float64(p_max_raw["reference_value"]) : maximum(p_max_ts["values"]) :
                                    maximum(p_max_ts["values"])
                        gen_ts_flag = true
                    else
                        @warn "Generator \"$gen_name\" has a time series UID that doesn't match the HDF5 dataset UID. Building time series data for this generator using values."
                        p_max_mw = 0.0
                        p_max_ts = nothing
                    end
                end
            elseif !isnothing(raw_vals) && !isempty(raw_vals)
                # Handle monthly or other time-varying p_max
                p_max_vals = Float64.(raw_vals)
                p_max_mw   = maximum(p_max_vals)

                model_type = string(get(comp_fields, "model_type", ""))
                n_vals = length(p_max_vals)
                if n_vals > 0 && n_vals < length(timestamps) && n_vals % 12 == 0 && model_type == "HY"
                    @info "Generator \"$gen_name\" has monthly p_max values (len=$n_vals) with no time_series_uid. Expanding across timestamps."
                    p_max_ts = Dict("values" => _fill_monthly_timeseries(p_max_raw, timestamps))
                else
                    @warn "Generator \"$gen_name\" has time-varying p_max values but no time_series_uid. However, there are $(length(p_max_vals)) values which doesn't match expected 12 for monthly data. Building time series data for this generator using persistent values."
                    p_max_ts   = p_max_raw  # keep raw for time series attachment
                end
            else
                # No HDF5 loaded AND no inline "values" array: extract static capacity from scale_factor or reference_value
                sf = get(p_max_raw, "scale_factor", nothing)
                ref = get(p_max_raw, "reference_value", nothing)
                if !isnothing(sf)
                    p_max_mw = sf isa AbstractVector ? sum(Float64.(sf)) : Float64(sf)
                elseif !isnothing(ref)
                    p_max_mw = Float64(ref)
                else
                    p_max_mw = 0.0
                end
                @warn "Generator \"$gen_name\" references external time series or has null values, and no HDF5 dataset is loaded. Setting static p_max_mw = $p_max_mw with no time series."
                p_max_ts = nothing
            end
            gen_ts_flag = !isnothing(p_max_ts)
        else
            p_max_mw = Float64(something(p_max_raw, 0.0))
            p_max_ts = nothing
            gen_ts_flag = false
        end

        p_min_raw = get(comp_fields, "p_min", 0.0)
        if p_min_raw isa AbstractDict
            p_min_mw = maximum(Float64.(something(get(p_min_raw, "values", [0.0]),0.0)))
        else
            p_min_mw = Float64(p_min_raw)
        end

        # ── bus, area, zone ──────────────────────────────────────────────────────
        bus_raw  = get(comp_fields, "bus", nothing)
        bus_name = _resolve_bus(bus_raw)

        area_name = let a = get(comp_fields, "area", nothing)
            if !isnothing(a)
                string(a)
            else
                # Look up from bus → area mapping
                found = nothing
                if !isnothing(bus_name)
                    for (area, buses) in area_bus_mapping
                        if bus_name in buses; found = area; break; end
                    end
                end
                found
            end
        end

        zone_name = let z = get(comp_fields, "zone", nothing)
            if !isnothing(z)
                string(z)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (zone, buses) in zone_bus_mapping
                        if bus_name in buses; found = zone; break; end
                    end
                end
                found
            end
        end

        # ── startup / shutdown ───────────────────────────────────────────────────
        su_data = _parse_startup(comp_fields)

        # ── heat rate curve ──────────────────────────────────────────────────────
        hr_points = _parse_heat_rate_points(comp_fields, p_max_mw)

        fuel_cost = Float64(get(comp_fields, "fuel_cost", 0.0))

        # ── EIA Mapping ──────────────────────────────────────────────────────
        eia_mapping = get(comp_fields, "eia", nothing)

        comp_ext = Dict{String, Any}()
        comp_ext["model_type"] = string(get(comp_fields, "model_type", ""))
        if (eia_mapping !== nothing && eia_mapping isa AbstractDict)
            if (haskey(eia_mapping, "data_type") && (eia_mapping["data_type"] == "multiple_eia"))
                comp_ext["plant_id"] = get.(eia_mapping["values"], "plantid", 99999)
                comp_ext["gen_id"] = get.(eia_mapping["values"], "genid", "None")
            else
                comp_ext["plant_id"] = Int(get(eia_mapping, "plantid", 99999))
                comp_ext["gen_id"] = get(eia_mapping, "genid", "None")
            end
        end

        # in_service handling - Some of them have a time series now
        raw_in_service = get(comp_fields, "in_service", true)
        in_service_val = if raw_in_service isa AbstractDict
            !isempty(get(raw_in_service, "values", []))
        else
            Bool(raw_in_service)
        end

        (
            name             = gen_name,
            bus_name         = bus_name,
            fuel             = string(get(comp_fields, "fuel", "OTHER")),
            fuel_code        = string(get(comp_fields, "fuel_code", "")),
            unit_type        = string(get(comp_fields, "unit_type", "THERMAL")),
            model_type       = string(get(comp_fields, "model_type", "")),
            p_max_mw         = p_max_mw,
            p_min_mw         = p_min_mw,
            p_max_ts         = p_max_ts,   # raw EGRET dict if time-varying, else nothing
            ramp_up_mw_per_hr   = Float64(get(comp_fields, "ramp_up_60min",   get(comp_fields, "ramp_agc", p_max_mw))),
            ramp_down_mw_per_hr = Float64(get(comp_fields, "ramp_down_60min", get(comp_fields, "ramp_agc", p_max_mw))),
            min_up_time_h    = Float64(get(comp_fields, "min_up_time",   0.0)),
            min_down_time_h  = Float64(get(comp_fields, "min_down_time", 0.0)),
            startup_cold_heat_mmbtu = su_data.cold_heat,
            startup_warm_heat_mmbtu = su_data.warm_heat,
            startup_hot_heat_mmbtu  = su_data.hot_heat,
            startup_cold_time_h     = su_data.cold_time,
            startup_warm_time_h     = su_data.warm_time,
            startup_hot_time_h      = su_data.hot_time,
            non_fuel_startup_cost   = Float64(get(comp_fields, "non_fuel_startup_cost", 0.0)),
            shutdown_cost    = Float64(get(comp_fields, "shutdown_cost", 0.0)),
            fuel_cost_per_mmbtu = fuel_cost,
            heat_rate_io     = hr_points,  # Vector of (x=MW, y=MMBTU/hr)
            mbase_mva        = Float64(get(comp_fields, "mbase", base_MVA)),
            pg_mw            = Float64(get(comp_fields, "pg", 0.0)),
            qg_mvar          = Float64(get(comp_fields, "qg", 0.0)),
            initial_status   = Bool(abs(get(comp_fields, "initial_status", 0)) > 0),
            in_service        = in_service_val,
            area_name        = area_name,
            zone_name        = zone_name,
            generator_type   = string(get(comp_fields, "generator_type", get(comp_fields, "unit_type", "thermal"))),
            comp_ext        = comp_ext
        )
    end

    @info "Successfully parsed generators in the JSON."
    return generators, gen_ts_flag
end
=#
function _parse_generators(components::DICT, bus_name_to_id::Dict,
    area_bus_mapping::Dict, zone_bus_mapping::Dict,
    base_MVA::Float64; ds_uid = nothing,
    ds_values = nothing, ts::AbstractVector) where {DICT <: AbstractDict}

    # ── Ensure unit_type is present ──────────────────────────────────────────────
    if !all(haskey.(values(components), "unit_type"))
        for (comp_name, comp_fields) in components
            fuel = get(comp_fields, "fuel", nothing)
            if fuel !== nothing
                comp_fields["unit_type"] = _resolve_fuel!(fuel_pm_mapping, string(fuel), "THERMAL")
            end
        end
    end

    # ── Normalize fuel / unit_type strings ───────────────────────────────────────
    for (comp_name, comp_fields) in components
        fuel = get(comp_fields, "fuel", nothing)
        if fuel !== nothing
            comp_fields["fuel"] = _resolve_fuel!(fuel_mapping, string(fuel), string(fuel))
        end
        if !haskey(comp_fields, "unit_type")
            raw_fuel = string(get(comp_fields, "fuel", "THERMAL"))
            comp_fields["unit_type"] = _resolve_fuel!(fuel_pm_mapping, raw_fuel, "THERMAL")
        end
    end

    gen_ts_flag = false
    num_ts = length(ts)
    available_uids = isnothing(ds_uid) ? nothing : ds_uid[:]
    ts_keys = ("timestamps", "times", "time_keys", "dt")

    generators = map(collect(pairs(components))) do (gen_name, comp_fields)
        model_type = string(get(comp_fields, "model_type", ""))

        # ── 1. Parse in_service (scalar Bool or persistent/monthly time series) ──
        raw_in_service = get(comp_fields, "in_service", true)
        in_service_ts  = nothing

        if raw_in_service isa AbstractDict
            raw_ins_vals = get(raw_in_service, "values", nothing)
            if !isnothing(raw_ins_vals) && !isempty(raw_ins_vals)
                ins_dict_num = Dict{String, Any}(
                    "values" => Float64.(Bool.(raw_ins_vals))
                )
                for tk in ts_keys
                    haskey(raw_in_service, tk) && (ins_dict_num[tk] = raw_in_service[tk])
                end
                in_service_ts  = _fill_timestamped_timeseries(ins_dict_num, ts; default_val = 1.0)
                in_service_val = any(!iszero, in_service_ts)
            else
                in_service_val = false
            end
        else
            in_service_val = Bool(raw_in_service)
        end

        # ── 2. Parse p_max (scalar Float64, HDF5 UID(s), or inline time series) ───
        p_max_raw = get(comp_fields, "p_max", 0.0)
        p_max_mw  = 0.0
        p_max_ts  = nothing

        # TODO: Ideally, we want to represent individual units (based on the distributed bus factor)
        # in RA analysis (because it matters). For now, sum all time_series_uid associated with a
        # generator to leverage HDF5 time series without restructuring JSON or PSY construction logic.
        if p_max_raw isa AbstractDict
            raw_vals = get(p_max_raw, "values", nothing)

            if haskey(p_max_raw, "time_series_uid") && !isnothing(available_uids)
                uid = p_max_raw["time_series_uid"]
                if uid isa Vector
                    @info "Generator \"$gen_name\" has multiple time series UIDs. Attempting to attach time series data from HDF5 based on matching UIDs and summing values if multiple matches are found."
                    for (individual_uid, individual_sf) in zip(uid, p_max_raw["scale_factor"])
                        if individual_uid in available_uids
                            @info "Attaching time series data from HDF5 to generator \"$gen_name\" based on matching UID: $individual_uid."
                            ts_values = get_chunk(ds_uid, ds_values, individual_uid)
                            sf_val    = Float64(individual_sf)
                            p_max_mw += sf_val
                            scaled_ts = ts_values .* sf_val
                            p_max_ts  = isnothing(p_max_ts) ?
                                Dict("values" => scaled_ts) :
                                Dict("values" => (p_max_ts["values"] .+ scaled_ts))
                        else
                            @warn "Generator \"$gen_name\" has a time series UID ($individual_uid) that doesn't match the HDF5 dataset UID. This UID will be skipped for time series attachment."
                        end
                    end
                else
                    if uid in available_uids
                        @info "Attaching time series data from HDF5 to generator \"$gen_name\" based on matching UID."
                        sf_val   = Float64(p_max_raw["scale_factor"])
                        p_max_ts = Dict("values" => get_chunk(ds_uid, ds_values, uid) .* sf_val)
                        p_max_mw = (sf_val == 1.0 && haskey(p_max_raw, "reference_value")) ?
                            Float64(p_max_raw["reference_value"]) :
                            maximum(p_max_ts["values"])
                    else
                        @warn "Generator \"$gen_name\" has a time series UID that doesn't match the HDF5 dataset UID. Building time series data for this generator using values."
                    end
                end

            elseif !isnothing(raw_vals) && !isempty(raw_vals)
                p_max_vals = Float64.(raw_vals)
                p_max_mw   = haskey(p_max_raw, "reference_value") && !isnothing(p_max_raw["reference_value"]) ?
                    max(Float64(p_max_raw["reference_value"]), maximum(p_max_vals)) :
                    maximum(p_max_vals)
                n_vals     = length(p_max_vals)
                has_explicit_ts = any(k -> haskey(p_max_raw, k) && !isnothing(p_max_raw[k]), ts_keys)

                if n_vals == num_ts
                    p_max_ts = Dict("values" => p_max_vals)
                elseif has_explicit_ts
                    @info "Generator \"$gen_name\" ($model_type) has persistent/timestamped p_max values (len=$n_vals). Expanding across timestamps."
                    p_max_ts = Dict("values" => _fill_timestamped_timeseries(p_max_raw, ts; default_val = p_max_mw))
                elseif n_vals > 0 && n_vals < num_ts && n_vals % 12 == 0 && model_type == "HY"
                    @info "Generator \"$gen_name\" has monthly hydro p_max values (len=$n_vals) with no timestamps. Expanding across timestamps."
                    p_max_ts = Dict("values" => _fill_monthly_timeseries(p_max_raw, ts))
                else
                    @warn "Generator \"$gen_name\" ($model_type) has $(n_vals) p_max values without matching timestamps. Keeping raw dict."
                    p_max_ts = p_max_raw
                end

            else
                # No HDF5 loaded AND no inline "values" array: extract static capacity from scale_factor or reference_value
                sf  = get(p_max_raw, "scale_factor", nothing)
                ref = get(p_max_raw, "reference_value", nothing)
                if !isnothing(sf)
                    p_max_mw = sf isa AbstractVector ? sum(Float64.(sf)) : Float64(sf)
                elseif !isnothing(ref)
                    p_max_mw = Float64(ref)
                end
                @warn "Generator \"$gen_name\" references external time series or has null values, and no HDF5 dataset is loaded. Setting static p_max_mw = $p_max_mw with no time series."
            end
        else
            p_max_mw = Float64(something(p_max_raw, 0.0))
        end

        # ── 3. Combine in_service_ts with p_max (scalar or time series) ──────────
        if !isnothing(in_service_ts)
            if !isnothing(p_max_ts) && haskey(p_max_ts, "values")
                combined_vals = Float64.(p_max_ts["values"]) .* in_service_ts
                p_max_ts = Dict("values" => combined_vals)
                p_max_mw = max(p_max_mw, maximum(combined_vals))
            else
                p_max_ts = Dict("values" => p_max_mw .* in_service_ts)
            end
        end

        gen_ts_flag |= !isnothing(p_max_ts)

        # ── 4. Parse p_min ───────────────────────────────────────────────────────
        p_min_raw = get(comp_fields, "p_min", 0.0)
        if p_min_raw isa AbstractDict
            p_min_vals = get(p_min_raw, "values", nothing)
            p_min_mw = (!isnothing(p_min_vals) && !isempty(p_min_vals)) ? maximum(Float64.(p_min_vals)) : 0.0
        else
            p_min_mw = Float64(something(p_min_raw, 0.0))
        end

        # ── bus, area, zone ──────────────────────────────────────────────────────
        bus_raw  = get(comp_fields, "bus", nothing)
        bus_name = _resolve_bus(bus_raw)

        area_name = let a = get(comp_fields, "area", nothing)
            if !isnothing(a)
                string(a)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (area, buses) in area_bus_mapping
                        if bus_name in buses; found = area; break; end
                    end
                end
                found
            end
        end

        zone_name = let z = get(comp_fields, "zone", nothing)
            if !isnothing(z)
                string(z)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (zone, buses) in zone_bus_mapping
                        if bus_name in buses; found = zone; break; end
                    end
                end
                found
            end
        end

        # ── startup / shutdown ───────────────────────────────────────────────────
        su_data = _parse_startup(comp_fields)

        # ── heat rate curve ──────────────────────────────────────────────────────
        hr_points = _parse_heat_rate_points(comp_fields, p_max_mw)

        fuel_cost = Float64(get(comp_fields, "fuel_cost", 0.0))

        # ── EIA Mapping ──────────────────────────────────────────────────────────
        eia_mapping = get(comp_fields, "eia", nothing)

        comp_ext = Dict{String, Any}()
        comp_ext["model_type"] = model_type
        if (eia_mapping !== nothing && eia_mapping isa AbstractDict)
            if (haskey(eia_mapping, "data_type") && (eia_mapping["data_type"] == "multiple_eia"))
                comp_ext["plant_id"] = get.(eia_mapping["values"], "plantid", 99999)
                comp_ext["gen_id"] = get.(eia_mapping["values"], "genid", "None")
            else
                comp_ext["plant_id"] = Int(get(eia_mapping, "plantid", 99999))
                comp_ext["gen_id"] = get(eia_mapping, "genid", "None")
            end
        end

        (
            name                    = gen_name,
            bus_name                = bus_name,
            fuel                    = string(get(comp_fields, "fuel", "OTHER")),
            fuel_code               = string(get(comp_fields, "fuel_code", "")),
            unit_type               = string(get(comp_fields, "unit_type", "THERMAL")),
            model_type              = model_type,
            p_max_mw                = p_max_mw,
            p_min_mw                = p_min_mw,
            p_max_ts                = p_max_ts,
            ramp_up_mw_per_hr       = Float64(get(comp_fields, "ramp_up_60min",   get(comp_fields, "ramp_agc", p_max_mw))),
            ramp_down_mw_per_hr     = Float64(get(comp_fields, "ramp_down_60min", get(comp_fields, "ramp_agc", p_max_mw))),
            min_up_time_h           = Float64(get(comp_fields, "min_up_time",   0.0)),
            min_down_time_h         = Float64(get(comp_fields, "min_down_time", 0.0)),
            startup_cold_heat_mmbtu = su_data.cold_heat,
            startup_warm_heat_mmbtu = su_data.warm_heat,
            startup_hot_heat_mmbtu  = su_data.hot_heat,
            startup_cold_time_h     = su_data.cold_time,
            startup_warm_time_h     = su_data.warm_time,
            startup_hot_time_h      = su_data.hot_time,
            non_fuel_startup_cost   = Float64(get(comp_fields, "non_fuel_startup_cost", 0.0)),
            shutdown_cost           = Float64(get(comp_fields, "shutdown_cost", 0.0)),
            fuel_cost_per_mmbtu     = fuel_cost,
            heat_rate_io            = hr_points,
            mbase_mva               = Float64(get(comp_fields, "mbase", base_MVA)),
            pg_mw                   = Float64(get(comp_fields, "pg", 0.0)),
            qg_mvar                 = Float64(get(comp_fields, "qg", 0.0)),
            initial_status          = Bool(abs(get(comp_fields, "initial_status", 0)) > 0),
            in_service              = in_service_val,
            area_name               = area_name,
            zone_name               = zone_name,
            generator_type          = string(get(comp_fields, "generator_type", get(comp_fields, "unit_type", "thermal"))),
            comp_ext                = comp_ext
        )
    end

    @info "Successfully parsed generators in the JSON."
    return generators, gen_ts_flag
end
#####################################################################################
# Parse EGRET Storage elements → Vector of NamedTuples
#####################################################################################
#=
function _parse_storages(components::DICT, bus_name_to_id::Dict,
    area_bus_mapping::Dict, zone_bus_mapping::Dict,
    base_MVA::Float64) where {DICT <: AbstractDict}

    storages = map(collect(pairs(components))) do (stor_name, comp_fields)
        bus_raw  = get(comp_fields, "bus", nothing)
        bus_name = _resolve_bus(bus_raw)

        area_name = let a = get(comp_fields, "area", nothing)
            if !isnothing(a)
                string(a)
            else
                # Look up from bus → area mapping
                found = nothing
                if !isnothing(bus_name)
                    for (area, buses) in area_bus_mapping
                        if bus_name in buses; found = area; break; end
                    end
                end
                found
            end
        end

        zone_name = let z = get(comp_fields, "zone", nothing)
            if !isnothing(z)
                string(z)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (zone, buses) in zone_bus_mapping
                        if bus_name in buses; found = zone; break; end
                    end
                end
                found
            end
        end

        # ── EIA Mapping ──────────────────────────────────────────────────────
        eia_mapping = get(comp_fields, "eia", nothing)

        comp_ext = Dict{String, Any}()
        if (eia_mapping !== nothing && eia_mapping isa AbstractDict)
            if (haskey(eia_mapping, "data_type") && (eia_mapping["data_type"] == "multiple_eia"))
                comp_ext["plant_id"] = get.(eia_mapping["values"], "plantid", 99999)
                comp_ext["gen_id"] = get.(eia_mapping["values"], "genid", "None")
            else
                comp_ext["plant_id"] = Int(get(eia_mapping, "plantid", 99999))
                comp_ext["gen_id"] = get(eia_mapping, "genid", "None")
            end
        end

        _scalar_float(val, default::Float64; agg = maximum) =
        val isa AbstractDict ? (isempty(get(val, "values", [])) ? default : Float64(agg(val["values"]))) : Float64(val)
        raw_in_service = get(comp_fields, "in_service", true)
        in_service_val = raw_in_service isa AbstractDict ? !isempty(get(raw_in_service, "values", [])) : Bool(raw_in_service)

        (
            name                 = stor_name,
            bus_name             = bus_name,
            model_type           = string(get(comp_fields, "model_type", "BA")),
            max_discharge_mw     = _scalar_float(get(comp_fields, "max_discharge_rate", 0.0), 0.0; agg = maximum),
            min_discharge_mw     = _scalar_float(get(comp_fields, "min_discharge_rate", 0.0), 0.0; agg = minimum),
            max_charge_mw        = _scalar_float(get(comp_fields, "max_charge_rate", 0.0), 0.0; agg = maximum),
            min_charge_mw        = _scalar_float(get(comp_fields, "min_charge_rate", 0.0), 0.0; agg = minimum),
            energy_cap           = _scalar_float(get(comp_fields, "energy_capacity", 0.0), 0.0; agg = maximum),
            initial_SoC          = _scalar_float(get(comp_fields, "initial_state_of_charge", 0.0), 0.0; agg = first),
            min_SoC              = _scalar_float(get(comp_fields, "minimum_state_of_charge", 0.0), 0.0; agg = minimum),
            charge_efficiency    = _scalar_float(get(comp_fields, "charge_efficiency", 1.0), 1.0; agg = first),
            discharge_efficiency = _scalar_float(get(comp_fields, "discharge_efficiency", 1.0), 1.0; agg = first),
            id                   = string(get(comp_fields, "model_type", "")),
            mbase_mva            = _scalar_float(get(comp_fields, "mbase", base_MVA), Float64(base_MVA); agg = first),
            in_service           = in_service_val,
            area_name            = area_name,
            zone_name            = zone_name,
            comp_ext             = comp_ext
        )
    end
    @info "Successfully parsed storages in the JSON."
    return storages
end
=#
function _parse_storages(components::DICT, bus_name_to_id::Dict,
    area_bus_mapping::Dict, zone_bus_mapping::Dict,
    base_MVA::Float64; ts::AbstractVector) where {DICT <: AbstractDict}

    _scalar_float(val, default::Float64; agg = maximum) =
        val isa AbstractDict ? (isempty(get(val, "values", [])) ? default : Float64(agg(val["values"]))) : Float64(val)
    
    stor_ts_flag = false
    num_ts  = length(ts)
    ts_keys = ("timestamps", "times", "time_keys", "dt")

    storages = map(collect(pairs(components))) do (stor_name, comp_fields)
        # ── Parse max_discharge_rate (scalar Float64 or inline time series) ──────
        max_dis_raw = get(comp_fields, "max_discharge_rate", 0.0)
        max_dis_mw  = 0.0
        p_max_ts    = nothing

        if max_dis_raw isa AbstractDict
            raw_vals = get(max_dis_raw, "values", nothing)
            if !isnothing(raw_vals) && !isempty(raw_vals)
                dis_vals = Float64.(raw_vals)
                max_dis_mw = haskey(max_dis_raw, "reference_value") && !isnothing(max_dis_raw["reference_value"]) ?
                    max(Float64(max_dis_raw["reference_value"]), maximum(dis_vals)) :
                    maximum(dis_vals)
                n_vals = length(dis_vals)
                has_explicit_ts = any(k -> haskey(max_dis_raw, k) && !isnothing(max_dis_raw[k]), ts_keys)

                if n_vals == num_ts
                    p_max_ts = Dict("values" => dis_vals)
                elseif has_explicit_ts
                    @info "Storage \"$stor_name\" has persistent/timestamped max_discharge_rate values (len=$n_vals). Expanding across timestamps."
                    p_max_ts = Dict("values" => _fill_timestamped_timeseries(max_dis_raw, ts; default_val = max_dis_mw))
                elseif n_vals > 0 && n_vals < num_ts && n_vals % 12 == 0
                    @info "Storage \"$stor_name\" has monthly max_discharge_rate values (len=$n_vals). Expanding across timestamps."
                    p_max_ts = Dict("values" => _fill_monthly_timeseries(max_dis_raw, ts))
                else
                    @warn "Storage \"$stor_name\" has $(n_vals) max_discharge_rate values without matching timestamps. Keeping raw dict."
                    p_max_ts = max_dis_raw
                end
            else
                sf  = get(max_dis_raw, "scale_factor", nothing)
                ref = get(max_dis_raw, "reference_value", nothing)
                max_dis_mw = !isnothing(sf) ? Float64(sf) : (!isnothing(ref) ? Float64(ref) : 0.0)
            end
        else
            max_dis_mw = Float64(something(max_dis_raw, 0.0))
        end

        stor_ts_flag |= !isnothing(p_max_ts)

        # ── bus, area, zone ──────────────────────────────────────────────────────
        bus_raw  = get(comp_fields, "bus", nothing)
        bus_name = _resolve_bus(bus_raw)

        area_name = let a = get(comp_fields, "area", nothing)
            if !isnothing(a)
                string(a)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (area, buses) in area_bus_mapping
                        if bus_name in buses; found = area; break; end
                    end
                end
                found
            end
        end

        zone_name = let z = get(comp_fields, "zone", nothing)
            if !isnothing(z)
                string(z)
            else
                found = nothing
                if !isnothing(bus_name)
                    for (zone, buses) in zone_bus_mapping
                        if bus_name in buses; found = zone; break; end
                    end
                end
                found
            end
        end

        # ── EIA Mapping ──────────────────────────────────────────────────────
        eia_mapping = get(comp_fields, "eia", nothing)

        comp_ext = Dict{String, Any}()
        if (eia_mapping !== nothing && eia_mapping isa AbstractDict)
            if (haskey(eia_mapping, "data_type") && (eia_mapping["data_type"] == "multiple_eia"))
                comp_ext["plant_id"] = get.(eia_mapping["values"], "plantid", 99999)
                comp_ext["gen_id"] = get.(eia_mapping["values"], "genid", "None")
            else
                comp_ext["plant_id"] = Int(get(eia_mapping, "plantid", 99999))
                comp_ext["gen_id"] = get(eia_mapping, "genid", "None")
            end
        end

        raw_in_service = get(comp_fields, "in_service", true)
        in_service_val = raw_in_service isa AbstractDict ? !isempty(get(raw_in_service, "values", [])) : Bool(raw_in_service)

        (
            name                 = stor_name,
            bus_name             = bus_name,
            model_type           = string(get(comp_fields, "model_type", "BA")),
            max_discharge_mw     = max_dis_mw,
            min_discharge_mw     = _scalar_float(get(comp_fields, "min_discharge_rate", 0.0), 0.0; agg = minimum),
            max_charge_mw        = _scalar_float(get(comp_fields, "max_charge_rate", 0.0), 0.0; agg = maximum),
            min_charge_mw        = _scalar_float(get(comp_fields, "min_charge_rate", 0.0), 0.0; agg = minimum),
            energy_cap           = _scalar_float(get(comp_fields, "energy_capacity", 0.0), 0.0; agg = maximum),
            initial_SoC          = _scalar_float(get(comp_fields, "initial_state_of_charge", 0.0), 0.0; agg = first),
            min_SoC              = _scalar_float(get(comp_fields, "minimum_state_of_charge", 0.0), 0.0; agg = minimum),
            charge_efficiency    = _scalar_float(get(comp_fields, "charge_efficiency", 1.0), 1.0; agg = first),
            discharge_efficiency = _scalar_float(get(comp_fields, "discharge_efficiency", 1.0), 1.0; agg = first),
            p_max_ts             = p_max_ts,
            id                   = string(get(comp_fields, "model_type", "")),
            mbase_mva            = _scalar_float(get(comp_fields, "mbase", base_MVA), Float64(base_MVA); agg = first),
            in_service           = in_service_val,
            area_name            = area_name,
            zone_name            = zone_name,
            comp_ext             = comp_ext
        )
    end
    @info "Successfully parsed storages in the JSON."
    return storages, stor_ts_flag
end
#####################################################################################
# Select the areas argument for time_series_processing
#####################################################################################
_areas_da(EGRET_json_DA::AbstractDict, area_bus_mapping::AbstractDict) =
    haskey(EGRET_json_DA["elements"], "area") ?
    EGRET_json_DA["elements"]["area"] :
    sort(string.(collect(keys(area_bus_mapping))))

#####################################################################################
# parse_egretjson — DA only (Dict)
#####################################################################################
function parse_egretjson(EGRET_json_DA::DICT;
                         export_location::Union{Nothing, String} = nothing,
                         ds_ts= nothing, ds_uid = nothing,
                         ds_values = nothing, fid = nothing, h5_flag = nothing) where {DICT <: AbstractDict}
    if !haskey(EGRET_json_DA, "elements") || !haskey(EGRET_json_DA, "system")
        error("Please check the EGRET DA System JSON — missing 'elements' or 'system' key.")
    end

    if !haskey(EGRET_json_DA["system"], "uuid")
        @warn "System doesn't have a UUID assigned. Assigning a random UUID for export purposes. Consider adding a persistent UUID to your EGRET system JSON."
        EGRET_json_DA["system"]["uuid"] = string(UUIDs.uuid4())
    end

    elements = EGRET_json_DA["elements"]
    base_MVA = Float64(EGRET_json_DA["system"]["baseMVA"])

    @info "Parsing buses in EGRET JSON..."
    shunt = get(elements, "shunt", nothing)
    buses, bus_to_id, area_bus_mapping, zone_bus_mapping, load_ts_flag =
        _parse_buses(elements["bus"], elements["load"], elements; shunt = shunt, ds_uid = ds_uid, ds_values = ds_values)

    @info "Parsing branches in EGRET JSON..."
    branches = _parse_branches(elements["branch"])

    timestamps_DA = _parse_timestamps(EGRET_json_DA["system"], ds_ts = ds_ts)

    @info "Parsing generators in EGRET JSON..."
    generators, gen_ts_flag = _parse_generators(
        elements["generator"], bus_to_id, area_bus_mapping, zone_bus_mapping, base_MVA, ds_uid = ds_uid, ds_values = ds_values, ts = timestamps_DA)

    storages,stor_ts_flag = _parse_storages(
            elements["storage"], bus_to_id, area_bus_mapping, zone_bus_mapping, base_MVA, ts = timestamps_DA)

    areas_DA      = _areas_da(EGRET_json_DA, area_bus_mapping)

    # Close h5 file if open
    if h5_flag
        close(fid)
    end

    return EGRETData(
        base_MVA         = base_MVA,
        rt_flag          = false,
        buses            = buses,
        branches         = branches,
        generators       = generators,
        storages        = storages,
        area_bus_mapping = area_bus_mapping,
        zone_bus_mapping = zone_bus_mapping,
        system_DA        = EGRET_json_DA["system"],
        loads_DA         = elements["load"],
        gen_elements_DA  = elements["generator"],
        stor_elements_DA = elements["storage"],
        areas_DA         = areas_DA,
        timestamps_DA    = timestamps_DA,
        system_RT        = nothing,
        loads_RT         = nothing,
        gen_elements_RT  = nothing,
        stor_elements_RT = nothing,
        areas_RT         = nothing,
        timestamps_RT    = nothing,
        load_ts_flag     = load_ts_flag,
        gen_ts_flag      = gen_ts_flag,
        stor_ts_flag     = stor_ts_flag,
    )
end

#####################################################################################
# parse_egretjson — DA + RT (Dict)
#####################################################################################
function parse_egretjson(EGRET_json_DA::DICT, EGRET_json_RT::DICT;
                         export_location::Union{Nothing, String} = nothing) where {DICT <: AbstractDict}
    if !haskey(EGRET_json_RT, "elements") || !haskey(EGRET_json_RT, "system")
        error("Please check the EGRET RT System JSON — missing 'elements' or 'system' key.")
    end

    data = parse_egretjson(EGRET_json_DA; export_location = export_location)
    timestamps_RT = _parse_timestamps(EGRET_json_RT["system"])
    rt_elements   = EGRET_json_RT["elements"]

    return update_rt_data!(data, system_RT, loads_RT, gen_elements_RT, areas_RT, timestamps_RT)
    
end

#####################################################################################
# parse_egretjson — DA only (String path)
#####################################################################################
function parse_egretjson(EGRET_json_DA_location::String;
                         export_location::Union{Nothing, String} = nothing)
    if !isjson(EGRET_json_DA_location)
        error("DA System file must be a .json or .json.gz file: $EGRET_json_DA_location")
    end
   
    base_name = first(split(basename(EGRET_json_DA_location), "."))
    h5_path = joinpath(dirname(EGRET_json_DA_location), "$(base_name)_time_series.h5")

    if isfile(h5_path)
        @info "Found associated HDF5 time series file: $h5_path. Parsing available time series data from HDF5."
        fid, ds_ts, ds_uid, ds_values = parse_h5_timeseries(h5_path)
        h5_flag = true
    else
        # Set your defaults
        h5_flag = false
        fid = nothing
        ds_ts = nothing
        ds_uid = nothing
        ds_values = nothing
    end
    
    parse_egretjson(parse_json_file(EGRET_json_DA_location); export_location = export_location, ds_ts = ds_ts, ds_uid = ds_uid, ds_values = ds_values, fid = fid, h5_flag = h5_flag)
end

#####################################################################################
# parse_egretjson — DA + RT (String paths)
#####################################################################################
function parse_egretjson(EGRET_json_DA_location::String, EGRET_json_RT_location::String;
                         export_location::Union{Nothing, String} = nothing)
    if !isjson(EGRET_json_DA_location)
        error("DA System file must be a .json or .json.gz file: $EGRET_json_DA_location")
    end
    if !isjson(EGRET_json_RT_location)
        error("RT System file must be a .json or .json.gz file: $EGRET_json_RT_location")
    end
    parse_egretjson(
        parse_json_file(EGRET_json_DA_location),
        parse_json_file(EGRET_json_RT_location);
        export_location = export_location,
    )
end

#####################################################################################
# Parse h5 file and function to get chunks of data from the h5 file
#####################################################################################
function parse_h5_timeseries(path::String)
    fid = HDF5.h5open(path, "r")

    ds_ts = fid["timestamp"]
    ds_uid = fid["uid"]
    ds_values = fid["values"]

    return fid, ds_ts, ds_uid, ds_values
end

function get_chunk(ds_uid, ds_values, ts_uid)
    asset_idx = findfirst(ds_uid[:] .== ts_uid)
    return ds_values[asset_idx, :]
end