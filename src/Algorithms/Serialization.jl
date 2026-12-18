function StructUtils.lower(::MPIRecoStyle, file::MPIFile)
    return filepath(file)
end
function StructUtils.lift(::MPIRecoStyle, ::Type{T}, source::String) where {T<:MPIFile}
    return MPIFile(source), source
end
function StructUtils.lower(::MPIRecoStyle, file::MultiMPIFile)
    return filepath.(file)
end
function StructUtils.lift(::MPIRecoStyle, ::Type{MultiMPIFile}, source::Vector)
    files = MPIFile.(source)
    return MultiMPIFile(files), source
end
function StructUtils.lower(::MPIRecoStyle, file::MultiContrastFile)
    return filepath.(file)
end
function StructUtils.lift(::MPIRecoStyle, ::Type{MultiContrastFile}, source::Vector)
    files = MPIFile.(source)
    return MultiContrastFile(files), source
end


function StructUtils.lower(::MPIRecoStyle, range::UnitRange)
    return Dict{String, Any}(
        "start" => range.start,
        "stop" => range.stop
    )
end
function StructUtils.lift(::MPIRecoStyle, ::Type{T}, dict::Dict) where {T<:UnitRange}
    start = dict["start"]
    stop = dict["stop"]
    return UnitRange(start, stop), dict
end

function StructUtils.lower(::MPIRecoStyle, reg::T) where {T<:AbstractRegularization}
    dict = Dict{String, Any}(
        MODULE_TAG => string(parentmodule(T)),
        TYPE_TAG => string(nameof(T)),
        "λ" => reg.λ
    )
    
    # Add all other fields except λ
    for field in fieldnames(T)
        if field != :λ
            value = getfield(reg, field)
            # Skip empty sparse trafos or other empty collections
            if !(value isa AbstractArray && isempty(value))
                dict[string(field)] = StructUtils.lower(MPIRecoStyle(), value)
            end
        end
    end
    
    return dict
end

function StructUtils.lift(::MPIRecoStyle, ::Type{T}, dict::Dict{String, Any}) where {T<:AbstractRegularization}
    λ = dict["λ"]
    
    # Collect kwargs from all keys except λ and metadata
    filteredKeys = filter(x -> !(isequal("λ", x) || startswith(x, "_")), keys(dict))
    kwargs = Dict(Symbol(x) => dict[x] for x in filteredKeys)
    
    # Remove empty sparseTrafo if present
    if haskey(kwargs, :sparseTrafo) && isempty(kwargs[:sparseTrafo])
        pop!(kwargs, :sparseTrafo)
    end
    
    return T(λ; kwargs...), dict
end
function StructUtils.lift(style::MPIRecoStyle, ::Type{Vector{T}}, source::Vector) where {T<:AbstractRegularization}
    result = Any[]
    
    for val in source
        if val isa Dict && haskey(val, MODULE_TAG) && haskey(val, TYPE_TAG)
            # Has type metadata - get concrete type
            modDict = MODULE_DICT[]
            if isnothing(modDict)
                error("Cannot lift regularization without MODULE_DICT context")
            end
            
            mod_name = val[MODULE_TAG]
            type_name = val[TYPE_TAG]
            concrete_type = modDict[mod_name, type_name]
            
            if !isnothing(concrete_type)
                lifted, _ = StructUtils.lift(style, concrete_type, val)
                push!(result, lifted)
            else
                error("Cannot find type $type_name in module $mod_name")
            end
        else
            error("Regularization entry missing type metadata: $val")
        end
    end
    
    # Narrow vector to concrete type if possible
    return identity.(result), source
end

# Parameters that were set as a value and not as a plan
StructUtils.lower(::MPIRecoStyle, params::AbstractMPIRecoParameters) =
  StructUtils.lower(AbstractImageReconstruction.PLAN_STYLE[], toPlan(params))

# The penalties and constraints of Tomograph are stored with their type and fields, those of RegularizedLeastSquares as above
const StoredTerm = Union{L2, L1, TV, L21, Nuclear, LLR, OnPart, RealProjection, PositiveProjection, Projection}
function StructUtils.lower(style::MPIRecoStyle, term::T) where {T<:StoredTerm}
  dict = Dict{String, Any}(MODULE_TAG => string(parentmodule(T)), TYPE_TAG => string(nameof(T)))
  for field in fieldnames(T)
    value = getfield(term, field)
    isnothing(value) || (dict[string(field)] = lowerTermField(style, value))
  end
  return dict
end
StructUtils.lower(::MPIRecoStyle, term::Union{Transformed, PlugAndPlay}) =
  throw(ArgumentError("a plan with the penalty $(nameof(typeof(term))) can't be stored: its operator or model can't be written to a file"))
lowerTermField(style, value) = StructUtils.lower(style, value)
lowerTermField(style, names::Tuple{Vararg{Symbol}}) = collect(string.(names))
lowerTermField(style, block::NamedTuple) = [Dict{String, Any}("dim" => string(name), "size" => size) for (name, size) in pairs(block)]

termNames(names) = Tuple(Symbol.(names))
liftTerm(::Type{T}, style, dict) where {T<:Union{L2, L1}} = T(dict["lambda"])
liftTerm(::Type{<:TV}, style, dict) = TV(dict["lambda"]; dims = haskey(dict, "dims") ? termNames(dict["dims"]) : nothing, iterationsTV = dict["iterationsTV"])
liftTerm(::Type{T}, style, dict) where {T<:Union{L21, Nuclear}} = T(dict["lambda"]; dims = termNames(dict["dims"]))
liftTerm(::Type{<:LLR}, style, dict) = LLR(dict["lambda"]; block = (; (Symbol(b["dim"]) => b["size"] for b in dict["block"])...),
                                           randshift = dict["randshift"], fullyOverlapping = dict["fullyOverlapping"], L = dict["L"])
liftTerm(::Type{<:OnPart}, style, dict) = OnPart(termNames(dict["part"]), liftTerm(style, dict["term"]))
liftTerm(::Type{T}, style, dict) where {T<:Union{RealProjection, PositiveProjection}} = T()
liftTerm(::Type{<:Projection}, style, dict) = Projection(MODULE_DICT[][dict["f"][MODULE_TAG], dict["f"][TYPE_TAG]])
liftTerm(::Type{T}, style, dict) where {T<:AbstractRegularization} = first(StructUtils.lift(style, T, dict))
function liftTerm(style, dict)
  if !(dict isa Dict && haskey(dict, MODULE_TAG) && haskey(dict, TYPE_TAG))
    error("Entry of penalties or constraints is missing its type: $dict")
  end
  return liftTerm(MODULE_DICT[][dict[MODULE_TAG], dict[TYPE_TAG]], style, dict)
end
# Every entry of a vector is stored in this style, such as the terms of penalties and constraints
StructUtils.lower(style::MPIRecoStyle, values::AbstractVector) = [StructUtils.lower(style, value) for value in values]
# The types of the fields for constraints and penalties
StructUtils.lift(style::MPIRecoStyle, ::Type{AbstractVector}, source::Vector) = identity.([liftTerm(style, dict) for dict in source]), source
StructUtils.lift(style::MPIRecoStyle, ::Type{Penalties}, source::Vector) = StructUtils.lift(style, AbstractVector, source)
StructUtils.lift(style::MPIRecoStyle, ::Type{Penalties}, source::Dict) = liftTerm(style, source), source

function StructUtils.lower(::MPIRecoStyle, norm::T) where {T<:AbstractRegularizationNormalization}
    return Dict{String, Any}(
        MODULE_TAG => string(parentmodule(T)),
        TYPE_TAG => string(nameof(T))
    )
end

function StructUtils.lift(::MPIRecoStyle, ::Type{T}, dict::Dict) where {T<:AbstractRegularizationNormalization}
    return T(), dict
end
