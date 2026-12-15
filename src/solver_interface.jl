# MKL Pardiso as a solver of SparseArrays' interface for sparse solvers: `lu`, `cholesky` and
# `ldlt` with `alg = MKLPardisoAlg()` return an `MKLPardisoFactorization`, which keeps the
# factors in Pardiso's memory, and `lu!`, `cholesky!` and `ldlt!` refactorize it. SparseArrays
# gives it `ldiv!`, `rdiv!`, `\` and `/` from `SparseArrays.solver_solve!`.
#
# Pardiso reads a matrix in CSR. The CSC arrays of `A` are the CSR arrays of `transpose(A)`,
# and those of `tril(A)` the upper triangle of `transpose(A)`, which is what Pardiso reads for
# the symmetric and Hermitian matrix types. So Pardiso always holds `P = transpose(A)`, and
# solves `A`, `transpose(A)` and `adjoint(A)` as `transpose(P)`, `P` and `conj(P)`.

using SparseArrays: SparseSolver, SparseFactorization

"""
    Pardiso.MKLPardisoAlg(; iparm = ())

The MKL Pardiso solver, for `lu(A; alg = Pardiso.MKLPardisoAlg())`, and for `cholesky` and
`ldlt` of a Hermitian or real symmetric matrix, or `ldlt` of a complex symmetric one. It
takes real and complex matrices of floating-point, integer and rational numbers, which it
converts to `Float64` or `ComplexF64`, or keeps in `Float32` or `ComplexF32`. `iparm` holds
pairs `i => v` that set `iparm[i]` after Pardiso's defaults.

`lu` uses Pardiso's static pivoting, which perturbs small pivots instead of exchanging rows,
and corrects the solution by iterative refinement, so it does not report a singular matrix.

!!! compat "Julia 1.15"
    `MKLPardisoAlg` needs the interface for solvers of SparseArrays in Julia 1.15.
"""
struct MKLPardisoAlg <: SparseSolver
    iparm::Vector{Pair{Int,Int}}
end
MKLPardisoAlg(; iparm = ()) = MKLPardisoAlg(collect(Pair{Int,Int}, iparm))

const _PardisoConvertTypes = Union{Float16, Bool, Base.BitInteger, Rational{<:Base.BitInteger}}
_pardisoeltype(::Type{T}) where {T<:Union{Float32, Float64}} = T
_pardisoeltype(::Type{Complex{T}}) where {T<:Union{Float32, Float64}} = Complex{T}
_pardisoeltype(::Type{<:_PardisoConvertTypes}) = Float64
_pardisoeltype(::Type{<:Complex{<:_PardisoConvertTypes}}) = ComplexF64
_pardisoeltype(::Type) = nothing

function SparseArrays.solver_matrixtype(::typeof(lu), ::MKLPardisoAlg,
                                        ::Type{SparseMatrixCSC{Tv, Ti}}) where {Tv, Ti}
    T = _pardisoeltype(Tv)
    return T === nothing ? nothing : SparseMatrixCSC{T, Ti}
end
function SparseArrays.solver_matrixtype(::Union{typeof(cholesky), typeof(ldlt)}, ::MKLPardisoAlg,
                                        ::Type{W}) where {Tv, Ti, W<:Union{Hermitian{Tv, SparseMatrixCSC{Tv, Ti}}, Symmetric{Tv, SparseMatrixCSC{Tv, Ti}}}}
    T = _pardisoeltype(Tv)
    T === nothing && return nothing
    return W <: Hermitian ? Hermitian{T, SparseMatrixCSC{T, Ti}} : Symmetric{T, SparseMatrixCSC{T, Ti}}
end

"""
    Pardiso.MKLPardisoFactorization

The factorization that `lu`, `cholesky` and `ldlt` with `alg = Pardiso.MKLPardisoAlg()`
return. Its factors are in MKL Pardiso's memory, released when it is garbage collected.
"""
mutable struct MKLPardisoFactorization{T, Ti} <: SparseFactorization{T, Ti}
    ps::MKLPardisoSolver
    f::Symbol                        # :lu, :cholesky or :ldlt
    M::SparseMatrixCSC{T, MklInt}    # the matrix that Pardiso holds, as CSC arrays
    success::Bool
end

Base.size(F::MKLPardisoFactorization) = (n = size(F.M, 1); (n, n))
Base.size(F::MKLPardisoFactorization, i::Integer) = i <= 2 ? size(F.M, 1) : 1
LinearAlgebra.issuccess(F::MKLPardisoFactorization) = F.success
# the arrays that a solve reads, so that SparseArrays refuses an output that shares them
LinearAlgebra.aliasparts(F::MKLPardisoFactorization) =
    (F.M.colptr, F.M.rowval, F.M.nzval, F.ps.iparm, F.ps.perm, F.ps.pt)
Base.show(io::IO, F::MKLPardisoFactorization) =
    print(io, typeof(F), " (", F.f, ", ", MATRIX_STRING[get_matrixtype(F.ps)], ") of a ",
          size(F, 1), "×", size(F, 2), " matrix", F.success ? "" : ", failed")
Base.show(io::IO, ::MIME"text/plain", F::MKLPardisoFactorization) = show(io, F)

# Pardiso's matrix type for the factorization `f` of `A`
function _pardiso_mtype(f::Symbol, A)
    real = eltype(A) <: Real
    f === :lu && return real ? REAL_NONSYM : COMPLEX_NONSYM
    A isa Symmetric && !real && return COMPLEX_SYM
    f === :cholesky && return real ? REAL_SYM_POSDEF : COMPLEX_HERM_POSDEF
    return real ? REAL_SYM_INDEF : COMPLEX_HERM_INDEF
end

_fname(::typeof(lu)) = :lu
_fname(::typeof(cholesky)) = :cholesky
_fname(::typeof(ldlt)) = :ldlt

# The CSC arrays that Pardiso reads, in its index type: those of `A`, or of the triangle of a
# `Hermitian` or `Symmetric` `A` that Pardiso reads, the lower one. They are always a copy, as
# the caller may change `A`.
function _pardiso_matrix(A::SparseMatrixCSC{T}) where {T}
    return SparseMatrixCSC{T, MklInt}(A)
end
# For these matrix types Pardiso needs every diagonal entry, so a missing one is stored as zero.
function _pardiso_matrix(A::Union{Hermitian, Symmetric})
    L = tril(sparse(A))
    n = size(L, 1)
    missing = filter(j -> !any(==(j), view(rowvals(L), nzrange(L, j))), 1:n)
    if !isempty(missing)
        I, J, V = findnz(L)
        L = sparse(vcat(I, missing), vcat(J, missing), vcat(V, zeros(eltype(L), length(missing))), n, n)
    end
    return SparseMatrixCSC{eltype(L), MklInt}(L)
end

function _pardiso_new(alg::MKLPardisoAlg, f::Symbol, A)
    ps = MKLPardisoSolver()
    set_matrixtype!(ps, _pardiso_mtype(f, A))
    pardisoinit(ps)
    eltype(A) <: Union{Float32, ComplexF32} && set_iparm!(ps, 28, 1)
    for (i, v) in alg.iparm
        set_iparm!(ps, i, v)
    end
    return ps
end

# Analysis and numerical factorization (phase 12), or only the latter (phase 22).
function _pardiso_factor!(F::MKLPardisoFactorization{T}, phase::Phase, check::Bool) where {T}
    ps = F.ps
    set_phase!(ps, phase)
    B = Matrix{T}(undef, size(F, 1), 0)
    try
        pardiso(ps, B, F.M, B)
        F.success = true
    catch e
        F.success = false
        (check || !(e isa PardisoPosDefException)) && rethrow()
    end
    return F
end

function SparseArrays.solver_factorize(f::Union{typeof(lu), typeof(cholesky), typeof(ldlt)},
                                       alg::MKLPardisoAlg, A; check::Bool = true)
    LinearAlgebra.checksquare(A)
    name = _fname(f)
    ps = _pardiso_new(alg, name, A)
    M = _pardiso_matrix(A)
    F = MKLPardisoFactorization{eltype(M), SparseArrays.indtype(A isa SparseMatrixCSC ? A : parent(A))}(ps, name, M, false)
    return _pardiso_factor!(F, ANALYSIS_NUM_FACT, check)
end

function SparseArrays.solver_refactorize!(f::Union{typeof(lu), typeof(cholesky), typeof(ldlt)},
                                          F::MKLPardisoFactorization{T}, A; check::Bool = true) where {T}
    _fname(f) === F.f || throw(ArgumentError(lazy"a $(typeof(F)) of `$(F.f)` cannot be refactorized by `$(f)!`. Use `$f(A; alg = Pardiso.MKLPardisoAlg())`."))
    size(A) == size(F) || throw(DimensionMismatch(lazy"the factorization is of a $(size(F)) matrix, but the matrix is $(size(A))"))
    _pardiso_mtype(F.f, A) == get_matrixtype(F.ps) ||
        throw(ArgumentError(lazy"a $(typeof(F)) of a $(MATRIX_STRING[get_matrixtype(F.ps)]) matrix cannot be refactorized with a $(typeof(A))."))
    M = _pardiso_matrix(A)
    Mt = convert(SparseMatrixCSC{T, MklInt}, M)
    # the same pattern reuses the analysis
    same = SparseArrays.getcolptr(Mt) == SparseArrays.getcolptr(F.M) && rowvals(Mt) == rowvals(F.M)
    F.M = Mt
    return _pardiso_factor!(F, same ? NUM_FACT : ANALYSIS_NUM_FACT, check)
end

# iparm[12]: 0 solves with P, 1 with adjoint(P) and 2 with transpose(P)
function SparseArrays.solver_solve!(X::StridedVecOrMat{T}, F::MKLPardisoFactorization{T},
                                    B::StridedVecOrMat{T}, op) where {T}
    F.success || throw(LinearAlgebra.PosDefException(0))
    ps = F.ps
    n = size(F, 1)
    # Pardiso writes the solution apart from `B`, into columns that follow each other
    contiguous(Y) = stride(Y, 2) == n
    Y = contiguous(X) && X !== B ? X : Array{T}(undef, size(X))
    C = contiguous(B) ? B : copyto!(Array{T}(undef, size(B)), B)
    conjugate = op === adjoint && T <: Complex
    conjugate && (C = conj(C))
    set_iparm!(ps, 12, op === identity ? 2 : 0)
    set_phase!(ps, SOLVE_ITERATIVE_REFINE)
    pardiso(ps, Y, F.M, C)
    conjugate && conj!(Y)
    Y === X || copyto!(X, Y)
    return X
end
