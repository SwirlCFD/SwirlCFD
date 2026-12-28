using Aqua

# Aqua.jl's checks of the package as a whole: method ambiguities, unbound type parameters, exports
# that do not exist, methods added to others' functions on others' types, dependencies unused or
# without version bounds, and tasks that outlive precompilation.
@testset "Aqua.jl's checks" begin
    Aqua.test_all(SwirlCFD)
end

@testset "every exported name has a docstring" begin
    documented = keys(Base.Docs.meta(SwirlCFD))
    @test filter(n -> !(Base.Docs.Binding(SwirlCFD, n) in documented), names(SwirlCFD)) == [:SwirlCFD]
end
