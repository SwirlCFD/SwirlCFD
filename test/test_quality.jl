using Aqua

# Aqua.jl's checks of the package as a whole: method ambiguities, unbound type parameters, exports
# that do not exist, methods added to others' functions on others' types, dependencies unused or
# without version bounds, and tasks that outlive precompilation.
@testset "Aqua.jl's checks" begin
    Aqua.test_all(IncompressibleCFD)
end

@testset "every exported name has a docstring" begin
    documented = keys(Base.Docs.meta(IncompressibleCFD))
    @test filter(n -> !(Base.Docs.Binding(IncompressibleCFD, n) in documented), names(IncompressibleCFD)) == [:IncompressibleCFD]
end
