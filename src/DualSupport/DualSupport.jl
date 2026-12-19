module DualSupport

using ForwardDiff

export DualData, get_value, get_local_dual, get_m1_dual, get_00_dual, get_p1_dual,
       update_dual_data_value!, update_dual_data_local!,
       update_dual_data_mixed_p1!, update_dual_data_mixed_m1!, update_dual_data_mixed_full!

"""
    struct DualData{NVARS,TNUMBER,DUAL_TAG}

Contains the information to cast a dual number. Three caches are kept which allow to interpret the valua as a dual number dependent only on properties of the local cell, or as part of a three point stencil containing derivatives from three different points. Dual numbers produced from this will have as numeric type `TNUMBER` and as a dual tag `DUAL_TAG`. The Dual tag is required when running differentiable simulations, which will have nested dual numbers. Whenever a `DualData` mixes properties from more than one cell, values that should not be cast anymore are "poisoned" with `NaN`. For instance, properties computed by combining values from two cells should not be cast as a local dual with `NVARS` partial derivatives.

Fields:
- `data_local``: `Memory` field containing data to cast this value as a Dual with only partial derivatives relative to its own cell. It contains the value of the stored property and `NVARS` partial derivatives.
- `data_m1`: `Memory` field containing data to cast this value as a Dual when evaluating properties from one cell above (m1 stands for minus one). It contains the value of the stored property and `3*NVARS` partial derivatives. For example, a property that only depends on the variables in its own cell will only have its first NVARS partial derivatives being non-zero when cast this way.
- `data_00`: Same as `data_m1` but used to cast this value as a Dual when evaluating properties from its own cell.
- `data_p1`: Same as `data_m1` but used to cast this value as a Dual when evaluating properties from one cell above it.
"""
struct DualData{NVARS,TNUMBER,DUAL_TAG}
    data_local::Memory{TNUMBER}
    data_m1::Memory{TNUMBER}
    data_00::Memory{TNUMBER}
    data_p1::Memory{TNUMBER}
end

"""
    @inline function _get_dual_at(d::Memory{TNUMBER}, ::Val{N}, ::Type{DUAL_TAG}) where {TNUMBER,N,DUAL_TAG}

Returns a ForwardDiff.Dual object extracted from the cache `data` which is one of the fields of a `DualData`, which will have `DUALTAG` as its tag. `N` provides the number of partial derivatives needed for this case, when evaluating a local Dual this will be `NVARS`, when evaluating a Dual for a three-point stencil calculation it will be `3*NVARS`.
"""
@inline function _get_dual_at(data::Memory{TNUMBER}, ::Val{N}, ::Type{DUAL_TAG}) where {TNUMBER,N,DUAL_TAG}
    val = @inbounds data[1]
    partials = ForwardDiff.Partials{N,TNUMBER}(
        ntuple(i -> @inbounds(data[1 + i]), Val(N))
    )
    return ForwardDiff.Dual{DUAL_TAG,TNUMBER,N}(val, partials)
end

"""
    function DualData(nvars::Int, ::Type{TNUMBER}, ::Type{DUAL_TAG}; is_ind_var::Bool=false, ind_var_i::Int=0) where {TNUMBER,DUAL_TAG<:ForwardDiff.Tag}

Returns a DualData for a simulation with `nvars` independent variables, using a number type `TNUMBER` and a Dual tag `DUAL_TAG`. If this `DualData` stores one of the independent variables, then only one of the partial derivatives is non-zero (it is equal to 1). In that case when initializing one needs to specify `is_ind_var=true` and provide the index for the derivative in `ind_var_i`.
"""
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

"""
    @inline function Base.zero(::Type{DualData{NVARS,TNUMBER,DUAL_TAG}}) where {NVARS,TNUMBER,DUAL_TAG}

Constructs a zero for a specific type of `DualData`. This will have its value and all partials initialized as zero.
"""
@inline function Base.zero(::Type{DualData{NVARS,TNUMBER,DUAL_TAG}}) where {NVARS,TNUMBER,DUAL_TAG}
    return DualData(NVARS, TNUMBER, DUAL_TAG)
end

"""
    @inline function Base.convert(::Type{DualData{NVARS,TN1,DUAL_TAG}}, x::TN2) where {NVARS,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}

Conversion function for a scalar into `DualData`. Produces a `DualData` with a fixed value and all partial derivatives equal to zero.
"""
@inline function Base.convert(::Type{DualData{NVARS,TN1,DUAL_TAG}}, x::TN2) where {NVARS,TN1<:Number,TN2<:Number,DUAL_TAG<:ForwardDiff.Tag}
    dd = zero(DualData{NVARS,TN1,DUAL_TAG})
    update_dual_data_value!(dd, x)
    return dd
end

"""
    @inline get_value(dd::DualData)

Returns the scalar value associated of `dd`.
"""
@inline get_value(dd::DualData) = @inbounds dd.data_local[1]

"""
    @inline get_local_dual(dd::DualData)

Returns a `ForwardDiff.Dual` constructed from `dd`, which only contains `NVARS` derivatives corresponding to its own cell.
"""
@inline get_local_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.data_local, Val(NVARS), DUAL_TAG)

"""
    @inline get_m1_dual(dd::DualData)

Returns a `ForwardDiff.Dual` constructed from `dd`, which contains `3*NVARS` and is interpreted as a Dual from one cell below.
"""
@inline get_m1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.data_m1, Val(3 * NVARS), DUAL_TAG)

"""
    @inline get_00_dual(dd::DualData)

Returns a `ForwardDiff.Dual` constructed from `dd`, which contains `3*NVARS` and is interpreted as a Dual from the current cell.
"""
@inline get_00_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.data_00, Val(3 * NVARS), DUAL_TAG)

"""
    @inline get_m1_dual(dd::DualData)

Returns a `ForwardDiff.Dual` constructed from `dd`, which contains `3*NVARS` and is interpreted as a Dual from one cell above.
"""
@inline get_p1_dual(dd::DualData{NVARS,TNUMBER,DUAL_TAG}) where {NVARS,TNUMBER,DUAL_TAG} =
    _get_dual_at(dd.data_p1, Val(3 * NVARS), DUAL_TAG)

"""
    @inline function update_dual_data_value!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, value) where {NVARS,TNUMBER,DUAL_TAG}

Updates the scalar value of `dd` to `value`.
"""
@inline function update_dual_data_value!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, value) where {NVARS,TNUMBER,DUAL_TAG}
    @inbounds begin
        dd.data_local[1] = value
        dd.data_m1[1]    = value
        dd.data_00[1]   = value
        dd.data_p1[1]    = value
    end
    return dd
end

"""
    @inline function update_dual_data_local!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}

Updates the partial derivaties stored in `dd` with a Dual number `dual` with `NVARS` partial derivatives. 
"""
@inline function update_dual_data_local!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)

    d_loc = dd.data_local
    d_m1  = dd.data_m1
    d_00  = dd.data_00
    d_p1  = dd.data_p1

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

"""
    @inline function update_dual_data_local!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}

Updates the partial derivaties stored in `dd` with a Dual number `dual` with `3*NVARS` partial derivatives, which combines values of the present cell with the one above. This can no longer be cast as a local dual or a 3-point stencil dual from the cell below, so `dd.data_local` and `dd.data_m1` are poisoned with `NaN`. 
"""
@inline function update_dual_data_mixed_p1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.data_local
    d_m1  = dd.data_m1
    d_00  = dd.data_00
    d_p1  = dd.data_p1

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

"""
    @inline function update_dual_data_mixed_m1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}

Updates the partial derivaties stored in `dd` with a Dual number `dual` with `3*NVARS` partial derivatives, which combines values of the present cell with the one below. This can no longer be cast as a local dual or a 3-point stencil dual from the cell above, so `dd.data_local` and `dd.data_p1` are poisoned with `NaN`. 
"""
@inline function update_dual_data_mixed_m1!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    z = zero(TNUMBER)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.data_local
    d_m1  = dd.data_m1
    d_00  = dd.data_d00
    d_p1  = dd.data_p1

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

"""
    @inline function update_dual_data_mixed_full!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}

Updates the partial derivaties stored in `dd` with a Dual number `dual` with `3*NVARS` partial derivatives, which combines values of the present cell the one below and the one above. This can no longer be cast as a local dual or a 3-point stencil dual from below ar above, so `dd.data_local`, `dd.data_m1` and `dd.data_p1` are poisoned with `NaN`. 
"""
@inline function update_dual_data_mixed_full!(dd::DualData{NVARS,TNUMBER,DUAL_TAG}, dual) where {NVARS,TNUMBER,DUAL_TAG<:ForwardDiff.Tag}
    v = ForwardDiff.value(dual)
    p = ForwardDiff.partials(dual)
    nan_val = one(TNUMBER) + NaN

    d_loc = dd.data_local
    d_m1  = dd.data_m1
    d_00  = dd.data_d00
    d_p1  = dd.data_p1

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