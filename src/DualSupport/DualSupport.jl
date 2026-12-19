module DualSupport

using ForwardDiff
using StaticArrays

export DualData, get_value, get_local_dual, get_m1_dual, get_00_dual, get_p1_dual,
       update_dual_data_value!, update_dual_data_local!,
       update_dual_data_mixed_p1!, update_dual_data_mixed_m1!, update_dual_data_mixed_full!

mutable struct StarDiffCache{SIZE,TNUMBER,DUAL_TAG}
    dual_data::SVector{SIZE,TNUMBER}
end

function StarDiffCache(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG}) where {TNUMBER,DUAL_TAG}
    StarDiffCache{nvars + 1,TNUMBER,DUAL_TAG}(zero(SVector{nvars + 1,TNUMBER}))
end

@inline function get_dual(sdc::StarDiffCache{SIZE,TNUMBER,DUAL_TAG}) where {SIZE,TNUMBER,DUAL_TAG}
    d = sdc.dual_data
    @inbounds ForwardDiff.Dual{DUAL_TAG}(d[1], ForwardDiff.Partials(ntuple(i -> d[i + 1], Val(SIZE - 1))))
end

struct DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}
    diff_cache_local::StarDiffCache{NVARSP1,TNUMBER,DUAL_TAG}
    diff_cache_m1::StarDiffCache{THREENVARSP1,TNUMBER,DUAL_TAG}
    diff_cache_00::StarDiffCache{THREENVARSP1,TNUMBER,DUAL_TAG}
    diff_cache_p1::StarDiffCache{THREENVARSP1,TNUMBER,DUAL_TAG}
end

function DualData(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG};
                  is_ind_var::Bool=false, ind_var_i::Int=0) where {TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    nvarsp1 = nvars + 1
    threenvarsp1 = 3 * nvars + 1
    z = zero(TNUMBER)
    o = one(TNUMBER)

    if !is_ind_var
        return DualData{nvarsp1,threenvarsp1,TNUMBER,DUAL_TAG}(
            StarDiffCache{nvarsp1,TNUMBER,DUAL_TAG}(zero(SVector{nvarsp1,TNUMBER})),
            StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(zero(SVector{threenvarsp1,TNUMBER})),
            StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(zero(SVector{threenvarsp1,TNUMBER})),
            StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(zero(SVector{threenvarsp1,TNUMBER}))
        )
    end

    if ind_var_i < 1 || ind_var_i > nvars
        throw(ArgumentError("ind_var_i=$ind_var_i must be larger or equal to one and not greater than nvars=$nvars"))
    end

    v_loc = SVector{nvarsp1,TNUMBER}(ntuple(i -> i == 1 + ind_var_i ? o : z, Val(nvarsp1)))
    v_m1  = SVector{threenvarsp1,TNUMBER}(ntuple(i -> i == 1 + ind_var_i ? o : z, Val(threenvarsp1)))
    v_00  = SVector{threenvarsp1,TNUMBER}(ntuple(i -> i == 1 + nvars + ind_var_i ? o : z, Val(threenvarsp1)))
    v_p1  = SVector{threenvarsp1,TNUMBER}(ntuple(i -> i == 1 + 2 * nvars + ind_var_i ? o : z, Val(threenvarsp1)))

    return DualData{nvarsp1,threenvarsp1,TNUMBER,DUAL_TAG}(
        StarDiffCache{nvarsp1,TNUMBER,DUAL_TAG}(v_loc),
        StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(v_m1),
        StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(v_00),
        StarDiffCache{threenvarsp1,TNUMBER,DUAL_TAG}(v_p1)
    )
end

@inline function Base.zero(::Type{DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}}) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG}
    return DualData(SIZE1 - 1, TNUMBER, DUAL_TAG)
end

@inline function Base.convert(::Type{DualData{SIZE1,SIZE2,TN1,DUAL_TAG}}, x::TN2) where {SIZE1,SIZE2,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}
    dd = zero(DualData{SIZE1,SIZE2,TN1,DUAL_TAG})
    update_dual_data_value!(dd, x)
    return dd
end

@inline get_value(dd::DualData) = @inbounds dd.diff_cache_00.dual_data[1]
@inline get_local_dual(dd::DualData) = get_dual(dd.diff_cache_local)
@inline get_m1_dual(dd::DualData) = get_dual(dd.diff_cache_m1)
@inline get_00_dual(dd::DualData) = get_dual(dd.diff_cache_00)
@inline get_p1_dual(dd::DualData) = get_dual(dd.diff_cache_p1)

@inline function update_dual_data_value!(dd::DualData{SIZE1,SIZE2,TNUMBER}, value) where {SIZE1,SIZE2,TNUMBER}
    v = convert(TNUMBER, value)
    dd.diff_cache_local.dual_data = Base.setindex(dd.diff_cache_local.dual_data, v, 1)
    dd.diff_cache_m1.dual_data    = Base.setindex(dd.diff_cache_m1.dual_data, v, 1)
    dd.diff_cache_00.dual_data    = Base.setindex(dd.diff_cache_00.dual_data, v, 1)
    dd.diff_cache_p1.dual_data    = Base.setindex(dd.diff_cache_p1.dual_data, v, 1)
    return dd
end

@inline function update_dual_data_local!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    nvars = SIZE1 - 1
    v = convert(TNUMBER, ForwardDiff.value(dual))
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)

    dd.diff_cache_local.dual_data = SVector{SIZE1,TNUMBER}(ntuple(i -> i == 1 ? v : @inbounds(p[i - 1]), Val(SIZE1)))
    dd.diff_cache_m1.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i <= 1 + nvars ? @inbounds(p[i - 1]) : z), Val(SIZE2)))
    dd.diff_cache_00.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (1 + nvars < i <= 1 + 2 * nvars ? @inbounds(p[i - 1 - nvars]) : z), Val(SIZE2)))
    dd.diff_cache_p1.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i > 1 + 2 * nvars ? @inbounds(p[i - 1 - 2 * nvars]) : z), Val(SIZE2)))
    return dd
end

@inline function update_dual_data_mixed_p1!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    nvars = SIZE1 - 1
    v = convert(TNUMBER, ForwardDiff.value(dual))
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    dd.diff_cache_local.dual_data = Base.setindex(dd.diff_cache_local.dual_data, nan_val, 1)
    dd.diff_cache_p1.dual_data    = Base.setindex(dd.diff_cache_p1.dual_data, nan_val, 1)
    dd.diff_cache_m1.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i <= 1 + 2 * nvars ? @inbounds(p[i - 1 + nvars]) : z), Val(SIZE2)))
    dd.diff_cache_00.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i > 1 + nvars ? @inbounds(p[i - 1]) : z), Val(SIZE2)))
    return dd
end

@inline function update_dual_data_mixed_m1!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    nvars = SIZE1 - 1
    v = convert(TNUMBER, ForwardDiff.value(dual))
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    dd.diff_cache_local.dual_data = Base.setindex(dd.diff_cache_local.dual_data, nan_val, 1)
    dd.diff_cache_m1.dual_data    = Base.setindex(dd.diff_cache_m1.dual_data, nan_val, 1)
    dd.diff_cache_00.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i <= 1 + 2 * nvars ? @inbounds(p[i - 1]) : z), Val(SIZE2)))
    dd.diff_cache_p1.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : (i > 1 + nvars ? @inbounds(p[i - 1 - nvars]) : z), Val(SIZE2)))
    return dd
end

@inline function update_dual_data_mixed_full!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = convert(TNUMBER, ForwardDiff.value(dual))
    p = ForwardDiff.partials(dual)
    nan_val = one(TNUMBER) + NaN

    dd.diff_cache_local.dual_data = Base.setindex(dd.diff_cache_local.dual_data, nan_val, 1)
    dd.diff_cache_m1.dual_data    = Base.setindex(dd.diff_cache_m1.dual_data, nan_val, 1)
    dd.diff_cache_p1.dual_data    = Base.setindex(dd.diff_cache_p1.dual_data, nan_val, 1)
    dd.diff_cache_00.dual_data    = SVector{SIZE2,TNUMBER}(ntuple(i -> i == 1 ? v : @inbounds(p[i - 1]), Val(SIZE2)))
    return dd
end

end