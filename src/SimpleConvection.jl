module SimpleConvection

export adjust!, θfT, Tfθ

#==============================================================================#
# Structures

# struct ThermoVar{K,T} <: AbstractVector{T}
#     data::Vector{T}
# end


#==============================================================================#
# Functions

function adjust!(params, θ, p)
    i_min = 0
    i_max = 0
    instability = false

    @inbounds @simd for i in 2:length(θ)

        if θ[i]<=θ[i-1]
            if !instability
                instability=true
                i_min = i-1
            end
            i_max
            θ_mixed!(params, θ, p, i_min, i)

        else
            if instability
                return instability, i_min, i_max
            end
        end
    end

    # return instability, i_min, i_max

end

#------------------------------------------------------------------------------#

function adjust(params, T, p)

    θ_col = θfT(params, T, p)
    adjust!(params, θ_col, p)
    return Tfθ(params, θ_col, p)

end #function

#==============================================================================#

function θ_mix(params, θ, p, i_min, i_max)
    κ = params.κ
    num = 0.
        den = 0.
        @inbounds @simd for i in i_min:i_max
            num += θ[i]*p[i]^κ
            den += p[i]^κ
        end
    return num/den
end

function θ_mixed!(params, θ, p, i_min, i_max)
    θ_m = θ_mix(params, θ, p, i_min, i_max)
    for i in i_min:i_max
        θ[i] = θ_m
    end
    return θ
end

#==============================================================================#

function θfT(params, T, p)
    (; p_0, κ) = params
    return @. T * (p_0/p)^κ
end

function Tfθ(params, θ_col, p)
    (; p_0, κ) = params
    return @. θ_col * (p/p_0)^κ
end



end # module SimpleConvection
