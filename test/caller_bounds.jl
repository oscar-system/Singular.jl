using Singular
using Test
import Singular.Nemo

@testset "standard basis after a failed procedure" begin
    C, _ = Nemo.polynomial_ring(Nemo.ZZ, :t)
    R, _ = polynomial_ring(C, [:x])
    S, (u, v) = polynomial_ring(Singular.QQ, [:u, :v])
    I = Ideal(S, u^2 + v^2, u*v)
    setup = Singular.call_interpreter("""
        ring bounds_outer=0,y,dp;
        proc clear_bounds(int use_callback)
        {
          degBound=0; multBound=0;
          if (!use_callback) { ERROR("expected Singular error"); }
          number a=1; number b=2;
          return(a/b);
        }
        """)
    @test !setup[1]

    # Dividing 1 by 2 in ZZ[t] raises an exception in Nemo's Julia callback.
    state_query = "degBound; multBound; option(get);"
    for (use_callback, message) in [(0, "expected Singular error"), (1, "exact division")]
        with_degBound(4) do
            with_multBound(7) do
                before = Singular.call_interpreter(state_query)[2]
                @test_throws message Singular.low_level_caller_ring("clear_bounds", R, Any[use_callback])
                @test Singular.call_interpreter(state_query)[2] == before
                @test iszero(reduce(v^3, std(I)))
            end
        end
    end
end
