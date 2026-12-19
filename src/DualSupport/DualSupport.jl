#module DualSupport
#
#using ForwardDiff
#
#export DualData, get_value, get_local_dual, get_m1_dual, get_00_dual, get_p1_dual,
#       update_dual_data_value!, update_dual_data_local!,
#       update_dual_data_mixed_p1!, update_dual_data_mixed_m1!, update_dual_data_mixed_full!
#
## Unified backing storage layout inside `DualData.data::Memory{TNUMBER}`:
##   local : indices 1 : NVARSP1                          (value at 1, partials at 2 : NVARSP1)
##   m1    : indices (NVARSP1 + 1) + (0 : THREENVARSP1 - 1)
##   00    : indices (NVARSP1 + 1 + THREENVARSP1) + (0 : THREENVARSP1 - 1)
##   p1    : indices (NVARSP1 + 1 + 2*THREENVARSP1) + (0 : THREENVARSP1 - 1)
#struct DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}
#    data::Memory{TNUMBER}
#end
#
#@inline _local_base(::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}) where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} = 0
#@inline _m1_base(::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG})    where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} = NVARSP1
#@inline _00_base(::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG})    where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} = NVARSP1 + THREENVARSP1
#@inline _p1_base(::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG})    where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} = NVARSP1 + 2 * THREENVARSP1
#
#@inline function _get_dual_at(d::Memory{TNUMBER}, base::Int, ::Val{N}, ::Type{DUAL_TAG}) where {TNUMBER,N,DUAL_TAG}
#    val = @inbounds d[base + 1]
#    partials = ForwardDiff.Partials{N,TNUMBER}(
#        ntuple(i -> @inbounds(d[base + 1 + i]), Val(N))
#    )
#    return ForwardDiff.Dual{DUAL_TAG,TNUMBER,N}(val, partials)
#end
#
#function DualData(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG};
#                  is_ind_var::Bool=false, ind_var_i::Int=0) where {TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    nvarsp1 = nvars + 1
#    threenvarsp1 = 3 * nvars + 1
#    total_len = nvarsp1 + 3 * threenvarsp1
#
#    mem = Memory{TNUMBER}(undef, total_len)
#    fill!(mem, zero(TNUMBER))
#
#    dd = DualData{nvarsp1,threenvarsp1,TNUMBER,DUAL_TAG}(mem)
#
#    if !is_ind_var
#        return dd
#    end
#
#    if ind_var_i < 1 || ind_var_i > nvars
#        throw(ArgumentError("ind_var_i=$ind_var_i must be larger or equal to one and not greater than nvars=$nvars"))
#    end
#
#    o = one(TNUMBER)
#    d = dd.data
#    d[_local_base(dd) + 1 + ind_var_i] = o
#    d[_m1_base(dd)    + 1 + ind_var_i] = o
#    d[_00_base(dd)    + 1 + nvars + ind_var_i] = o
#    d[_p1_base(dd)    + 1 + 2 * nvars + ind_var_i] = o
#    return dd
#end
#
#@inline function Base.zero(::Type{DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}}) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG}
#    return DualData(SIZE1 - 1, TNUMBER, DUAL_TAG)
#end
#
#@inline function Base.convert(::Type{DualData{SIZE1,SIZE2,TN1,DUAL_TAG}}, x::TN2) where {SIZE1,SIZE2,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}
#    dd = zero(DualData{SIZE1,SIZE2,TN1,DUAL_TAG})
#    update_dual_data_value!(dd, x)
#    return dd
#end
#
#@inline get_value(dd::DualData) = @inbounds dd.data[_00_base(dd) + 1]
#
#@inline get_local_dual(dd::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}) where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _local_base(dd), Val(NVARSP1 - 1), DUAL_TAG)
#
#@inline get_m1_dual(dd::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}) where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _m1_base(dd), Val(THREENVARSP1 - 1), DUAL_TAG)
#
#@inline get_00_dual(dd::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}) where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _00_base(dd), Val(THREENVARSP1 - 1), DUAL_TAG)
#
#@inline get_p1_dual(dd::DualData{NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG}) where {NVARSP1,THREENVARSP1,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _p1_base(dd), Val(THREENVARSP1 - 1), DUAL_TAG)
#
#@inline function update_dual_data_value!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, value) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG}
#    d = dd.data
#    d[_local_base(dd) + 1] = value
#    d[_m1_base(dd)    + 1] = value
#    d[_00_base(dd)    + 1] = value
#    d[_p1_base(dd)    + 1] = value
#    return dd
#end
#
#@inline function update_dual_data_local!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    nvars = SIZE1 - 1
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    d = dd.data
#
#    b_loc = _local_base(dd)
#    b_m1  = _m1_base(dd)
#    b_00  = _00_base(dd)
#    b_p1  = _p1_base(dd)
#
#    d[b_loc + 1] = v
#    d[b_m1  + 1] = v
#    d[b_00  + 1] = v
#    d[b_p1  + 1] = v
#
#    @inbounds for i in 1:nvars
#        pi = p[i]
#        d[b_loc + 1 + i] = pi
#        d[b_m1  + 1 + i] = pi
#        d[b_00  + 1 + nvars + i] = pi
#        d[b_p1  + 1 + 2 * nvars + i] = pi
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_p1!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    nvars = SIZE1 - 1
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    z = zero(TNUMBER)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(dd)
#    b_m1  = _m1_base(dd)
#    b_00  = _00_base(dd)
#    b_p1  = _p1_base(dd)
#
#    @inbounds d[b_loc + 1] = nan_val
#    @inbounds d[b_p1  + 1] = nan_val
#    @inbounds d[b_m1  + 1] = v
#    @inbounds d[b_00  + 1] = v
#
#    @inbounds for i in 1:2*nvars
#        pi = p[i + nvars]
#        d[b_m1 + 1 + i] = pi
#        d[b_00 + 1 + nvars + i] = pi
#    end
#    @inbounds for i in 1:nvars
#        d[b_m1 + 1 + i + 2 * nvars] = z
#        d[b_00 + 1 + i] = z
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_m1!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    nvars = SIZE1 - 1
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    z = zero(TNUMBER)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(dd)
#    b_m1  = _m1_base(dd)
#    b_00  = _00_base(dd)
#    b_p1  = _p1_base(dd)
#
#    @inbounds d[b_loc + 1] = nan_val
#    @inbounds d[b_m1  + 1] = nan_val
#    @inbounds d[b_00  + 1] = v
#    @inbounds d[b_p1  + 1] = v
#
#    @inbounds for i in 1:2*nvars
#        pi = p[i]
#        d[b_00 + 1 + i] = pi
#        d[b_p1 + 1 + nvars + i] = pi
#    end
#    @inbounds for i in 1:nvars
#        d[b_00 + 1 + i + 2 * nvars] = z
#        d[b_p1 + 1 + i] = z
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_full!(dd::DualData{SIZE1,SIZE2,TNUMBER,DUAL_TAG}, dual) where {SIZE1,SIZE2,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    nvars = SIZE1 - 1
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(dd)
#    b_m1  = _m1_base(dd)
#    b_00  = _00_base(dd)
#    b_p1  = _p1_base(dd)
#
#    d[b_loc + 1] = nan_val
#    d[b_m1  + 1] = nan_val
#    d[b_p1  + 1] = nan_val
#    d[b_00  + 1] = v
#
#    @inbounds for i in 1:3*nvars
#        d[b_00 + 1 + i] = p[i]
#    end
#    return dd
#end
#
#end

#module DualSupport
#
#using ForwardDiff
#
#export DualData, get_value, get_local_dual, get_m1_dual, get_00_dual, get_p1_dual,
#       update_dual_data_value!, update_dual_data_local!,
#       update_dual_data_mixed_p1!, update_dual_data_mixed_m1!, update_dual_data_mixed_full!
#
## Unified backing storage layout inside `DualData.data::Memory{TNUMBER}`:
##   local : stride = NVARS + 1,       base = 0
##   m1    : stride = 3 * NVARS + 1,   base = stride_loc
##   00    : stride = 3 * NVARS + 1,   base = stride_loc + stride_stn
##   p1    : stride = 3 * NVARS + 1,   base = stride_loc + 2 * stride_stn
#struct DualData{NVARS,TNUMBER,DUAL_TAG}
#    data::Memory{TNUMBER}
#end
#
#@inline _stride_loc(::Type{DualData{N,T,TAG}}) where {N,T,TAG} = N + 1
#@inline _stride_stn(::Type{DualData{N,T,TAG}}) where {N,T,TAG} = 3 * N + 1
#
#@inline _local_base(::Type{DualData{N,T,TAG}}) where {N,T,TAG} = 0
#@inline _m1_base(DD::Type{<:DualData}) = _stride_loc(DD)
#@inline _00_base(DD::Type{<:DualData}) = _stride_loc(DD) + _stride_stn(DD)
#@inline _p1_base(DD::Type{<:DualData}) = _stride_loc(DD) + 2 * _stride_stn(DD)
#
#@inline _local_base(dd::DualData) = _local_base(typeof(dd))
#@inline _m1_base(dd::DualData)    = _m1_base(typeof(dd))
#@inline _00_base(dd::DualData)    = _00_base(typeof(dd))
#@inline _p1_base(dd::DualData)    = _p1_base(typeof(dd))
#
#@inline function _get_dual_at(d::Memory{TNUMBER}, base::Int, ::Val{N}, ::Type{DUAL_TAG}) where {TNUMBER,N,DUAL_TAG}
#    val = @inbounds d[base + 1]
#    partials = ForwardDiff.Partials{N,TNUMBER}(
#        ntuple(i -> @inbounds(d[base + 1 + i]), Val(N))
#    )
#    return ForwardDiff.Dual{DUAL_TAG,TNUMBER,N}(val, partials)
#end
#
#function DualData(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG};
#                  is_ind_var::Bool=false, ind_var_i::Int=0) where {TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    stride_loc = nvars + 1
#    stride_stn = 3 * nvars + 1
#    total_len = stride_loc + 3 * stride_stn
#
#    mem = Memory{TNUMBER}(undef, total_len)
#    fill!(mem, zero(TNUMBER))
#
#    DD = DualData{nvars,TNUMBER,DUAL_TAG}
#    dd = DD(mem)
#
#    if !is_ind_var
#        return dd
#    end
#
#    if ind_var_i < 1 || ind_var_i > nvars
#        throw(ArgumentError("ind_var_i=$ind_var_i must be larger or equal to one and not greater than nvars=$nvars"))
#    end
#
#    o = one(TNUMBER)
#    d = dd.data
#    @inbounds begin
#        d[_local_base(DD) + 1 + ind_var_i] = o
#        d[_m1_base(DD)    + 1 + ind_var_i] = o
#        d[_00_base(DD)    + 1 + nvars + ind_var_i] = o
#        d[_p1_base(DD)    + 1 + 2 * nvars + ind_var_i] = o
#    end
#    return dd
#end
#
#@inline function Base.zero(::Type{DualData{NVARS,TNUMBER,DUAL_TAG}}) where {NVARS,TNUMBER,DUAL_TAG}
#    return DualData(NVARS, TNUMBER, DUAL_TAG)
#end
#
#@inline function Base.convert(::Type{DualData{NVARS,TN1,DUAL_TAG}}, x::TN2) where {NVARS,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}
#    dd = zero(DualData{NVARS,TN1,DUAL_TAG})
#    update_dual_data_value!(dd, x)
#    return dd
#end
#
#@inline get_value(dd::DualData) = @inbounds dd.data[_00_base(dd) + 1]
#
#@inline get_local_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _local_base(typeof(dd)), Val(NVARS), DUAL_TAG)
#
#@inline get_m1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _m1_base(typeof(dd)), Val(3 * NVARS), DUAL_TAG)
#
#@inline get_00_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _00_base(typeof(dd)), Val(3 * NVARS), DUAL_TAG)
#
#@inline get_p1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
#    _get_dual_at(dd.data, _p1_base(typeof(dd)), Val(3 * NVARS), DUAL_TAG)
#
#@inline function update_dual_data_value!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, value) where {NVARS,TNUMBER,DUAL_TAG}
#    DD = typeof(dd)
#    d = dd.data
#    @inbounds begin
#        d[_local_base(DD) + 1] = value
#        d[_m1_base(DD)    + 1] = value
#        d[_00_base(DD)    + 1] = value
#        d[_p1_base(DD)    + 1] = value
#    end
#    return dd
#end
#
#@inline function update_dual_data_local!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    DD = typeof(dd)
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    d = dd.data
#
#    b_loc = _local_base(DD)
#    b_m1  = _m1_base(DD)
#    b_00  = _00_base(DD)
#    b_p1  = _p1_base(DD)
#
#    @inbounds begin
#        d[b_loc + 1] = v
#        d[b_m1  + 1] = v
#        d[b_00  + 1] = v
#        d[b_p1  + 1] = v
#
#        for i in 1:NVARS
#            pi = p[i]
#            d[b_loc + 1 + i] = pi
#            d[b_m1  + 1 + i] = pi
#            d[b_00  + 1 + NVARS + i] = pi
#            d[b_p1  + 1 + 2 * NVARS + i] = pi
#        end
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_p1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    DD = typeof(dd)
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    z = zero(TNUMBER)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(DD)
#    b_m1  = _m1_base(DD)
#    b_00  = _00_base(DD)
#    b_p1  = _p1_base(DD)
#
#    @inbounds begin
#        d[b_loc + 1] = nan_val
#        d[b_p1  + 1] = nan_val
#        d[b_m1  + 1] = v
#        d[b_00  + 1] = v
#
#        for i in 1:2*NVARS
#            pi = p[i + NVARS]
#            d[b_m1 + 1 + i] = pi
#            d[b_00 + 1 + NVARS + i] = pi
#        end
#        for i in 1:NVARS
#            d[b_m1 + 1 + i + 2 * NVARS] = z
#            d[b_00 + 1 + i] = z
#        end
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_m1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    DD = typeof(dd)
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    z = zero(TNUMBER)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(DD)
#    b_m1  = _m1_base(DD)
#    b_00  = _00_base(DD)
#    b_p1  = _p1_base(DD)
#
#    @inbounds begin
#        d[b_loc + 1] = nan_val
#        d[b_m1  + 1] = nan_val
#        d[b_00  + 1] = v
#        d[b_p1  + 1] = v
#
#        for i in 1:2*NVARS
#            pi = p[i]
#            d[b_00 + 1 + i] = pi
#            d[b_p1 + 1 + NVARS + i] = pi
#        end
#        for i in 1:NVARS
#            d[b_00 + 1 + i + 2 * NVARS] = z
#            d[b_p1 + 1 + i] = z
#        end
#    end
#    return dd
#end
#
#@inline function update_dual_data_mixed_full!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
#    DD = typeof(dd)
#    v = ForwardDiff.value(dual)
#    p = ForwardDiff.partials(dual)
#    nan_val = one(TNUMBER) + NaN
#    d = dd.data
#
#    b_loc = _local_base(DD)
#    b_m1  = _m1_base(DD)
#    b_00  = _00_base(DD)
#    b_p1  = _p1_base(DD)
#
#    @inbounds begin
#        d[b_loc + 1] = nan_val
#        d[b_m1  + 1] = nan_val
#        d[b_p1  + 1] = nan_val
#        d[b_00  + 1] = v
#
#        for i in 1:3*NVARS
#            d[b_00 + 1 + i] = p[i]
#        end
#    end
#    return dd
#end
#
#end

module DualSupport

using ForwardDiff

export DualData, get_value, get_local_dual, get_m1_dual, get_00_dual, get_p1_dual,
       update_dual_data_value!, update_dual_data_local!,
       update_dual_data_mixed_p1!, update_dual_data_mixed_m1!, update_dual_data_mixed_full!

# 3-cache backing layout:
#   local_data : Memory{TNUMBER} of length NVARS + 1       (value at 1, partials at 2 : NVARS + 1)
#   stencil    : 3 × Memory{TNUMBER} of length 3*NVARS + 1 (m1, 00, p1)
struct DualData{NVARS,TNUMBER,DUAL_TAG}
    local_data::Memory{TNUMBER}
    m1_data::Memory{TNUMBER}
    d00_data::Memory{TNUMBER}
    p1_data::Memory{TNUMBER}
end

@inline function _get_dual_at(d::Memory{TNUMBER}, ::Val{N}, ::Type{DUAL_TAG}) where {TNUMBER,N,DUAL_TAG}
    val = @inbounds d[1]
    partials = ForwardDiff.Partials{N,TNUMBER}(
        ntuple(i -> @inbounds(d[1 + i]), Val(N))
    )
    return ForwardDiff.Dual{DUAL_TAG,TNUMBER,N}(val, partials)
end

function DualData(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG};
                  is_ind_var::Bool=false, ind_var_i::Int=0) where {TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    len_loc = nvars + 1
    len_stn = 3 * nvars + 1

    mem_loc = Memory{TNUMBER}(undef, len_loc)
    mem_m1  = Memory{TNUMBER}(undef, len_stn)
    mem_00  = Memory{TNUMBER}(undef, len_stn)
    mem_p1  = Memory{TNUMBER}(undef, len_stn)

    fill!(mem_loc, zero(TNUMBER))
    fill!(mem_m1,  zero(TNUMBER))
    fill!(mem_00,  zero(TNUMBER))
    fill!(mem_p1,  zero(TNUMBER))

    dd = DualData{nvars,TNUMBER,DUAL_TAG}(mem_loc, mem_m1, mem_00, mem_p1)

    if !is_ind_var
        return dd
    end

    if ind_var_i < 1 || ind_var_i > nvars
        throw(ArgumentError("ind_var_i=$ind_var_i must be larger or equal to one and not greater than nvars=$nvars"))
    end

    o = one(TNUMBER)
    @inbounds begin
        mem_loc[1 + ind_var_i] = o
        mem_m1[1 + ind_var_i] = o
        mem_00[1 + nvars + ind_var_i] = o
        mem_p1[1 + 2 * nvars + ind_var_i] = o
    end
    return dd
end

@inline function Base.zero(::Type{DualData{NVARS,TNUMBER,DUAL_TAG}}) where {NVARS,TNUMBER,DUAL_TAG}
    return DualData(NVARS, TNUMBER, DUAL_TAG)
end

@inline function Base.convert(::Type{DualData{NVARS,TN1,DUAL_TAG}}, x::TN2) where {NVARS,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}
    dd = zero(DualData{NVARS,TN1,DUAL_TAG})
    update_dual_data_value!(dd, x)
    return dd
end

@inline get_value(dd::DualData) = @inbounds dd.d00_data[1]

@inline get_local_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.local_data, Val(NVARS), DUAL_TAG)

@inline get_m1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.m1_data, Val(3 * NVARS), DUAL_TAG)

@inline get_00_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.d00_data, Val(3 * NVARS), DUAL_TAG)

@inline get_p1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.p1_data, Val(3 * NVARS), DUAL_TAG)

@inline function update_dual_data_value!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, value) where {NVARS,TNUMBER,DUAL_TAG}
    @inbounds begin
        dd.local_data[1] = value
        dd.m1_data[1]    = value
        dd.d00_data[1]   = value
        dd.p1_data[1]    = value
    end
    return dd
end

@inline function update_dual_data_local!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)

    d_loc = dd.local_data
    d_m1  = dd.m1_data
    d_00  = dd.d00_data
    d_p1  = dd.p1_data

    @inbounds begin
        d_loc[1] = v
        d_m1[1]  = v
        d_00[1]  = v
        d_p1[1]  = v

        for i in 1:NVARS
            pi = p[i]
            d_loc[1 + i] = pi
            d_m1[1 + i] = pi
            d_00[1 + NVARS + i] = pi
            d_p1[1 + 2 * NVARS + i] = pi
        end
    end
    return dd
end

@inline function update_dual_data_mixed_p1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.local_data
    d_m1  = dd.m1_data
    d_00  = dd.d00_data
    d_p1  = dd.p1_data

    @inbounds begin
        d_loc[1] = nan_val
        d_p1[1]  = nan_val
        d_m1[1]  = v
        d_00[1]  = v

        for i in 1:2*NVARS
            pi = p[i + NVARS]
            d_m1[1 + i] = pi
            d_00[1 + NVARS + i] = pi
        end
        for i in 1:NVARS
            d_m1[1 + i + 2 * NVARS] = z
            d_00[1 + i] = z
        end
    end
    return dd
end

@inline function update_dual_data_mixed_m1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.local_data
    d_m1  = dd.m1_data
    d_00  = dd.d00_data
    d_p1  = dd.p1_data

    @inbounds begin
        d_loc[1] = nan_val
        d_m1[1]  = nan_val
        d_00[1]  = v
        d_p1[1]  = v

        for i in 1:2*NVARS
            pi = p[i]
            d_00[1 + i] = pi
            d_p1[1 + NVARS + i] = pi
        end
        for i in 1:NVARS
            d_00[1 + i + 2 * NVARS] = z
            d_p1[1 + i] = z
        end
    end
    return dd
end

@inline function update_dual_data_mixed_full!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.local_data
    d_m1  = dd.m1_data
    d_00  = dd.d00_data
    d_p1  = dd.p1_data

    @inbounds begin
        d_loc[1] = nan_val
        d_m1[1]  = nan_val
        d_p1[1]  = nan_val
        d_00[1]  = v

        for i in 1:3*NVARS
            d_00[1 + i] = p[i]
        end
    end
    return dd
end

end