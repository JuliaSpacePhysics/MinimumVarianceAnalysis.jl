@testitem "Quantity packages infer field and preserve units" begin
    import Unitful, DynamicQuantities, FlexUnits
    using MinimumVarianceAnalysis: normal_component_error

    B = hcat(cosd.(0:30:180), sind.(0:30:180), 0.1 .* ones(7))
    E = hcat(0.1 .* ones(7), 0.05 .* ones(7), cosd.(0:30:180))
    FB = mva_eigen(B; dim = 1)

    for (uB, uE, strip, dim) in (
        (Unitful.uparse("T"), Unitful.uparse("mV/m"), Unitful.ustrip, Unitful.dimension),
        (DynamicQuantities.uparse("T"), DynamicQuantities.uparse("V/m"), DynamicQuantities.ustrip, DynamicQuantities.dimension),
        (FlexUnits.UnitRegistry.uparse("T"), FlexUnits.UnitRegistry.uparse("V/m"), FlexUnits.ustrip, FlexUnits.dimension),
    )
        Fq = mva_eigen(B .* uB; dim = 1)
        @test Fq.field == :B
        @test strip.(Fq.values) ≈ FB.values
        @test all(dim.(Fq.values) .== Ref(dim(uB^2)))
        @test Fq.vectors ≈ FB.vectors
        @test dim(normal_component_error(Fq)) == dim(uB)

        FE = mva_eigen(E .* uE; dim = 1)
        @test FE.field == :E
        @test FE.vectors[:, 1] ≈ [0.0, 0.0, 1.0] || FE.vectors[:, 1] ≈ [0.0, 0.0, -1.0]
    end
end
