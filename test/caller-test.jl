@testset "caller.Lib" begin
    R, (x, y) = polynomial_ring(Singular.ZZ, ["x", "y"])
    @test Singular.LibSets.isEqualInt(R, Singular.ZZ(1), Singular.ZZ(1)) == 1

    R, (x, y) = polynomial_ring(Singular.QQ, ["x", "y"])

    # Input tests
    @test 1 == Singular.LibSets.isEqualInt(R, 1, 1)
    @test 1 == Singular.LibSets.isEqualInt(R, x, x)
    @test 1 == Singular.LibSets.isEqualInt(R, "aa", "aa")
    @test 1 == Singular.LibSets.isEqualInt(R, Singular.QQ(1), Singular.QQ(1))
    @test 1 == Singular.LibSets.isEqualInt(R, [1,2,3], [1,2,3])
    @test 1 == Singular.LibSets.isEqualInt(R, [1 2; 3 4], [1 2; 3 4])
    @test 1 == Singular.LibSets.isEqualInt(R, BigInt[1 2; 3 4],
                                              Nemo.matrix(Nemo.ZZ, [1 2; 3 4]))

    R, (x,y,z) = polynomial_ring(Singular.QQ, ["x", "y", "z"])

    i1 = Singular.LibPolylib.cyclic(R, 3)
    i2 = Ideal( R, x+y+z, x*y+x*z+y*z, x*y*z-1 )
    @test equal(i1, i2)

    vec = FreeModule(R,2)([x,y])
    mod = Singular.Module(R, vec)
    i1 = Singular.LibPolylib.mod2id(R,mod,[1,2])
    i2 = Ideal(R, x^2, x*y, y^2, x^2 )
    @test equal(i1, i2)

    i1 = Ideal(R, x, y)
    i2 = Ideal(R, x^2, x*y, y^2, x, y)
    mod = Singular.LibPolylib.id2mod(R, i1, [1,2])
    i1 = Singular.LibPolylib.mod2id(R, mod, [1,2])
    @test equal(i1,i2)
    @test Singular.LibPolylib.content(R,vec) == 1
    @test Singular.LibPolylib.lcm(R,x) == x

    i1 = Ideal(R, x*z, y*z, x^3-y^3)
    @test Singular.LibStandard.res(R,i1,0) isa Singular.sresolution
    i1 = Ideal(R, x*z, y*z, x^3-y^3)
    @test Singular.LibPrimdec.primdecGTZ(R,i1) isa Array

    i1 = Ideal(R, x*z, y*z, x^3-y^3)
    @test Singular.LibNormal.normal(R, i1, "withDelta", "prim") isa Array

    @test Singular.LibNormal.normal(i1, "withDelta", "prim") isa Array

    R, (x, y, z) = polynomial_ring(Singular.QQ, ["x", "y", "z"])
    m = Singular.Matrix(R, [0 1 2; 2 1 0])
    id = Singular.LibSing4ti2.markov4ti2(m)
    id = std(id)
    @test 0 == reduce(x*z-y^2, id)

    R, (x, y, z, w) = polynomial_ring(Singular.QQ, ["x", "y", "z", "w"])
    m = Singular.Matrix(R, [0 1 2 3; 3 2 1 0])
    id = Singular.LibSing4ti2.graver4ti2(m)
    id = std(id)
    @test 0 == reduce(x*z-y^2, id)
    @test 0 == reduce(x^2*w-y^3, id)
    @test 0 == reduce(x*w-y*z, id)
    @test 0 == reduce(y*w-z^2, id)
    @test 0 == reduce(x*w^2-z^3, id)

    R, (x1, x2, x3, x4, x5, x6, x7, x8, x9) =
                      polynomial_ring(Singular.QQ, ["x"*string(i) for i in 1:9])
    m = Singular.Matrix(R, [1  1  1 -1 -1 -1  0  0  0;
                            1  1  1  0  0  0 -1 -1 -1;
                            0  1  1 -1  0  0 -1  0  0;
                            1  0  1  0 -1  0  0 -1  0;
                            1  1  0  0  0 -1  0  0 -1;
                            0  1  1  0 -1  0  0  0 -1;
                            1  1  0  0 -1  0 -1  0  0])
    id = Singular.LibSing4ti2.hilbert4ti2(m)
    id = std(id)
    @test 0 == reduce(x1^2*x3*x5*x6^2*x7*x8^2 - 1, id)
    @test 0 == reduce(x1*x3^2*x4^2*x5*x8^2*x9 - 1, id)
    @test 0 == reduce(x2^2*x3*x4^2*x5*x7*x9^2 - 1, id)
    @test 0 == reduce(x1*x2^2*x5*x6^2*x7^2*x9 - 1, id)
    @test 0 == reduce(x1*x2*x3*x4*x5*x6*x7*x8*x9 - 1, id)
end

@testset "caller restores options after errors" begin
    R, _ = polynomial_ring(Singular.QQ, ["x"])
    setup = Singular.libSingular.call_interpreter("""
        intvec issue6421_saved_options=option(get);
        option(noredSB); option(noredTail); option(noredThrough); option(nointStrategy);
        proc issue6421_error()
        {
          option(redSB); option(redTail); option(redThrough); option(intStrategy);
          ERROR(\"expected test error\");
        }
        proc issue6421_success() { option(redSB); return(1); }
        """)
    @test !setup[1]

    try
        options_before = Singular.libSingular.call_interpreter("option();")[2]
        @test_throws ErrorException Singular.low_level_caller_ring("issue6421_error", R, Any[])
        options_after = Singular.libSingular.call_interpreter("option();")[2]
        @test options_after == options_before

        @test_throws ErrorException Singular.low_level_caller("issue6421_error", Any[])
        options_after = Singular.libSingular.call_interpreter("option();")[2]
        @test options_after == options_before

        @test_throws ErrorException Singular.low_level_caller_ring("issue6421_missing", R, Any[])
        options_after = Singular.libSingular.call_interpreter("option();")[2]
        @test options_after == options_before

        current_ring_setup = Singular.libSingular.call_interpreter("""
            ring issue6421_current_ring=0,(y),dp;
            option(noredSB); option(noredTail); option(noredThrough); option(nointStrategy);
            """)
        @test !current_ring_setup[1]
        try
            current_ring_options_before = Singular.libSingular.call_interpreter("option();")[2]
            @test_throws ErrorException Singular.low_level_caller("issue6421_error", Any[])
            current_ring_options_after = Singular.libSingular.call_interpreter("option();")[2]
            @test current_ring_options_after == current_ring_options_before
        finally
            current_ring_cleanup = Singular.libSingular.call_interpreter("kill issue6421_current_ring;")
            @test !current_ring_cleanup[1]
        end

        @test Singular.low_level_caller_ring("issue6421_success", R, Any[]) == 1
        options_after_success = Singular.libSingular.call_interpreter("option();")[2]
        @test occursin("redSB", options_after_success)
    finally
        Singular.libSingular.call_interpreter("""
            option(set, issue6421_saved_options);
            kill issue6421_saved_options;
            kill issue6421_error;
            kill issue6421_success;
            """)
    end
end

@testset "caller restores degree and multiplicity bounds" begin
    # A Julia exception in a coefficient callback unwinds the native interpreter.
    # Isolate that interpreter from the rest of the caller tests.
    script = joinpath(@__DIR__, "caller_bounds.jl")
    project = dirname(Base.active_project())
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project $script`
    @test success(pipeline(cmd; stdout=stdout, stderr=stderr))
end

@testset "caller.LibFinvar" begin
   Qw, (w,) = FunctionField(QQ, ["w"])
   K, w = AlgebraicExtensionField(Qw, w^2+w+1)
   R, (x, y, z) = polynomial_ring(K, ["x","y","z"])
   M1 = Matrix(R, [0 1 0; 0 0 1; 1 0 0])
   M2 = Matrix(R, [1 0 0; 0 w 0; 0 0 w^2])
   P, S, IS = Singular.LibFinvar.invariant_ring(M1, M2)
   @test P isa Singular.smatrix{Singular.spoly{Singular.n_algExt{Rationals}}}
   @test typeof(P) == typeof(S) == typeof(IS)
   @test nrows(P) == 1
   @test ncols(P) == 3
end

@testset "caller.LibSolve" begin
   R, (x,) = polynomial_ring(Singular.QQ, ["s"])
   l = Singular.LibSolve.solve(Ideal(R, [x^5+1]), "nodisplay")
   S = l[1]
   @test S isa Singular.PolyRing{Singular.n_unknownsingularcoefficient}
   for y in l[2][:SOL]
      @test isa(y^5+1, Singular.n_unknownsingularcoefficient)
   end
end

@testset "caller.LibNormal" begin
   R, (x, y, z) = polynomial_ring(QQ, ["x", "y", "z"])
   I = Ideal(R, z-x^4, z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_Q}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]) == QQ

   F, a = FiniteField(5, 3, "b")
   R, (x, y, z) = polynomial_ring(F, ["x", "y", "z"])
   I = Ideal(R, a*z-x^4, z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_GF}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]*a) == F

   R, (x, y, z) = polynomial_ring(Fp(17), ["x", "y", "z"])
   I = Ideal(R, z-x^4, z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_Zp}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]) == Fp(17)

   F, (a, b, c) = FunctionField(Fp(17), ["a", "b", "c"])
   R, (x, y, z) = polynomial_ring(F, ["x", "y", "z"])
   I = Ideal(R, a*z-x^4, b*c*z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_transExt{N_ZpField}}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]*a) == F

   F, (a, b, c) = FunctionField(QQ, ["a", "b", "c"])
   R, (x, y, z) = polynomial_ring(F, ["x", "y", "z"])
   I = Ideal(R, a*z-x^4, b*c*z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_transExt{Rationals}}
   @test base_ring(gens(l[1][1][2][:norid])[1]) == F
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]*a) == F

   F, (Fa,) = FunctionField(QQ, ["a"])
   K, a = AlgebraicExtensionField(F, Fa^2 + 1)
   R, (x, y, z) = polynomial_ring(K, ["x", "y", "z"])
   I = Ideal(R, a*z-x^4, z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_algExt{Rationals}}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]*a) == K

   F, (Fa,) = FunctionField(Fp(7), ["a"])
   K, a = AlgebraicExtensionField(F, Fa^2 + 1)
   R, (x, y, z) = polynomial_ring(K, ["x", "y", "z"])
   I = Ideal(R, a*z-x^4, z-y^6)
   l = Singular.LibNormal.normal(I)
   S = l[1][1][1]
   @test S isa Singular.PolyRing{n_algExt{N_ZpField}}
   @test base_ring(gens(l[1][1][2][:norid])[1]*gens(S)[1]*a) == K
end

@testset "caller.lists" begin
    r, (x, y) = polynomial_ring(QQ, ["x", "y"])
    f = y^2*(y-1)^3-x^5
    A1 = Any[Any[Ideal(r, [x,y-1]), 1],2]
    A2 = Any[Any[Ideal(r, [y^2-y+1, x]), 1],3]
    A3 = Any[Any[Ideal(r, [r(1), y-x]), x],-2]
    D = Any[A1, A2]
    E = Any[A3]
    L = Singular.LibHess.RiemannRochHess(r, f, Any[D, E], "free")

    @test length(L[1]) == 5
    @test L[2] == x^5
    # The real test here is that the QQ-span of L[1] == the Q-span of the five
    # polys below. The weaker ideal equality test is sufficient and is less
    # cumbersome to type.
    @test equal(Ideal(r, L[1]), Ideal(r,
            3*x^5 + x^3*y^2 - 4*x^2*y^3 - x^3*y + 4*x^2*y^2 + 3*y^4 - 6*y^3 + 3*y^2,
            5*x^3*y^2 - 5*x^2*y^3 - 2*x^3*y + 5*x^2*y^2,
            5*x^4*y - 5*x^3*y^2 + 3*x^3*y,
            5*x^5 - 5*x^4*y + 3*x^3*y,
            x^5 + 2*x^4*y - 3*x*y^4 + 6*x*y^3 - 3*x*y^2
          ))

    R, (x, y, z) = polynomial_ring(QQ, ["x", "y", "z"])
    F = y^2*(y-z)-x^3
    I = Ideal(R, [x, y-z])
    J = Ideal(R, [x-z, y])
    M = Singular.LibHess.RiemannRochHess(R, F, Any[I, J], "ideals")

    @test length(M[1]) == 2
    @test length(findall(P->P== y, M[1])) == 1
    @test length(findall(P->P== x, M[1])) == 1
    @test M[2] == x
end

@testset "caller.lookup_library_symbol" begin
    F = FiniteField(3, 1, "a")[1]
    R, (x, y, z) = polynomial_ring(F, ["x", "y", "z" ])
    A = Matrix(R, [0 1 0; -1 0 0; 0 0 -1])
    Singular.LibFinvar.reynolds_molien(A, "")

    x = Singular.lookup_library_symbol("Finvar", "newring")
    @test length(x) == 2
    @test x[1] isa PolyRing
    @test x[2][:M] isa smatrix

    @test_throws Exception Singular.lookup_library_symbol("Finvar", "meiyou")
    @test_throws Exception Singular.lookup_library_symbol("blah", "bluh")
end

@testset "caller.noncommutative" begin
    F, (q1, q2) = FunctionField(QQ, ["q1", "q2"])
    R, (x, y, z) = polynomial_ring(F, ["x", "y", "z"])
    S, (x, y, z) = GAlgebra(R, Singular.Matrix(R, [0 q2 q1; 0 0 1; 0 0 0]),
                               Singular.Matrix(R, [0 x z; 0 0 0; 0 0 0]))
    @test Singular.LibNctools.ndcond(S) isa sideal

    AA, (x, y, z, t) = polynomial_ring(QQ, ["x", "y", "z", "t"])
    D = zero_matrix(AA, 4, 4)
    D[1,2] = -z; D[1,3] = 2*x; D[2,3] = -2*y
    A, (x, y, z, t) = GAlgebra(AA, 1, D)
    @test Singular.LibCentral.center(A, 3) isa sideal
end

@testset "#647" begin
    R, (x, y, z) = polynomial_ring(QQ, ["x","y","z"])
    v = vector(R,zero(R))
    M = Singular.Module(R,v)
    S = Singular.LibSheafcoh.sheafCohBGG(M,-3,10)
    T = reshape(Int64[1,-1,-1,0,0,-1,0,0,0,0,0,1,0,0,3,0,0,6,0,0,10,0,0,15,0,0,21,0,0,28,0,0,36,0,0,45,-1,0,55,-1,-1,66], 3, 14)
    @test S == T
end

@testset "#595" begin
    Singular.libSingular.call_interpreter("ring r=0,(x,y,z),dp;")
    a = Singular.lookup_library_symbol("Top", "r")
    Singular.libSingular.call_interpreter("poly f = x;")
    a = Singular.lookup_library_symbol("Top", "r")
    Singular.libSingular.call_interpreter("ideal I = y;")
    a = Singular.lookup_library_symbol("Top", "r")
    GC.gc(true)
    @test length(string(a)) > 2
end

@testset "random" begin
    Singular.randseed!(1)
    @test Singular.libSingular.random() == 16807
    @test Singular.libSingular.random() == 282475249
end

@testset "Nemo coeffs" begin
    F = Nemo.fraction_field(Nemo.polynomial_ring(Nemo.ZZ)[1])
    R, x = Singular.polynomial_ring(F, [:x])
    S = Singular.create_ring_from_singular_ring(Singular.libSingular.rCopy(R.ptr))
    @test base_ring(R) == base_ring(S)
end

@testset "caller.isGB" begin
    # `hilbPoly` computes a standard basis unless the argument is known to be one
    R, (x, y, z) = polynomial_ring(Singular.QQ, ["x", "y", "z"])
    # the generators are not a standard basis, their leading ideal is (x^2, x*y)
    I = Ideal(R, x^2 - y*z, x*y)
    L = Ideal(R, x^2, x*y)
    @test !I.isGB
    hp = Singular.LibPolylib.hilbPoly(R, I)
    @test hp == Singular.LibPolylib.hilbPoly(R, std(I))
    @test hp != Singular.LibPolylib.hilbPoly(R, std(L))
    I.isGB = true
    @test Singular.LibPolylib.hilbPoly(R, I) == Singular.LibPolylib.hilbPoly(R, std(L))
end

@testset "caller.isGB.setindex" begin
    # replacing a generator of a standard basis gives an ideal that is not known to
    # be a standard basis, so that library procedures compute one
    R, (x, y) = polynomial_ring(Singular.QQ, ["x", "y"])
    K = std(Ideal(R, x^2, y^2))
    K[findfirst(==(y^2), gens(K))] = x*y + y^2
    @test !K.isGB
    @test Singular.LibPolylib.hilbPoly(R, K) == Singular.LibPolylib.hilbPoly(R, std(K))
end

@testset "caller.isGB.map_ideal" begin
    # the image of a standard basis is not a standard basis in general, but it is
    # for a map that fixes the variables
    R, (x, y) = polynomial_ring(Singular.QQ, ["x", "y"])
    I = std(Ideal(R, x^2, y^2))
    J = Singular.map_ideal(Singular.AlgebraHomomorphism(R, R, [x, x + y]), I)
    @test !J.isGB
    @test Singular.LibPolylib.hilbPoly(R, J) == Singular.LibPolylib.hilbPoly(R, std(J))
    @test Singular.map_ideal(Singular.AlgebraHomomorphism(R, R, [x, y]), I).isGB
end

@testset "caller.isGB.module" begin
    # `GKdim` computes a standard basis of a module unless it is known to be one
    R, (x, y, z) = polynomial_ring(Singular.QQ, ["x", "y", "z"])
    M = Singular.Module(R, vector(R, x^2 - y*z), vector(R, x*y))
    L = Singular.Module(R, vector(R, x^2), vector(R, x*y))
    @test !M.isGB
    @test Singular.LibGkdim.GKdim(R, M) == Singular.LibGkdim.GKdim(R, std(M))
    @test Singular.LibGkdim.GKdim(R, M) != Singular.LibGkdim.GKdim(R, std(L))
    M.isGB = true
    @test Singular.LibGkdim.GKdim(R, M) == Singular.LibGkdim.GKdim(R, std(L))
end
