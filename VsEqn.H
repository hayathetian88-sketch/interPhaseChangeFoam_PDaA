// スリップ速度 Vs の準定常式（非定常項なし）
//   (U·∇)Vs + Vs/τ_AM = -grad(p_rgh)/(ρ_l C_AM)
// 各時間ステップの最初の外部反復でのみ解く（interPhaseChangeFoam.C）。
// 解 Vs_eq と前ステップの Vs0 を Vs = λ Vs_eq + (1-λ) Vs0 で混ぜ、
// pEqn 用に Vs = HbyVs - DVs*grad(p_rgh) と分解する。
{
    const dimensionedScalar& nu = mixture->nuw();

    // ---- パラメータ（PIMPLE 辞書）----
    const dimensionedScalar CAM
    (
        "CAM", dimless, pimple.dict().getOrDefault<scalar>("CAM", 0.5)
    );
    const dimensionedScalar dMaxVs
    (
        "dMaxVs", dimLength, pimple.dict().getOrDefault<scalar>("dMaxVs", 1e-3)
    );
    const dimensionedScalar sigmaVs
    (
        "sigmaVs", dimForce/dimLength, pimple.dict().getOrDefault<scalar>("sigmaVs", 0.072)
    );
    // 時間ステップ間の緩和係数 λ（0.5 で 1 ステップおきの振動を打ち消す）
    const scalar lambdaVs = pimple.dict().getOrDefault<scalar>("VsTimeRelax", 0.5);

    // 前ステップ終了時の Vs
    const volVectorField Vs0("Vs0", Vs);

    // ---- 気泡半径の逆数（R <= dMaxVs/2）----
    limitedAlpha1 = min(max(alpha1, scalar(1e-5)), scalar(1));
    rRb = mixture->rRb(limitedAlpha1)();
    const volScalarField rRbEff("rRbEff", max(rRb, 2.0/dMaxVs));

    // 圧力勾配（fvSchemes で grad(p_rgh_Vs) か default が必要）
    const volVectorField gradP(fvc::grad(p_rgh, "grad(p_rgh_Vs)"));
    Vt = -gradP/(rho1*CAM);

    // ---- We と変形による抗力の倍率 F = G(chi)（Moore 1965）----
    We = rho1*magSqr(Vs)*(2.0/rRbEff)/sigmaVs;

    Fdrag = dimensionedScalar(dimless, 1.0);
    forAll(Fdrag, celli)
    {
        const scalar c = Foam::min(1.0 + 9.0/64.0*We[celli], 2.0);
        if (c > 1.0 + 1e-4)
        {
            const scalar s = Foam::sqrt(c*c - 1.0);
            const scalar a = Foam::acos(1.0/c);
            Fdrag[celli] =
                (1.0/3.0)*Foam::cbrt(pow4(c))*pow3(s)*(s - (2.0 - c*c)*a)/sqr(c*c*a - s);
        }
    }

    // ---- 1/τ_AM = 9 ν rRb² F / C_AM（Levich 48/Re × Moore G）----
    const volScalarField rTauAM
    (
        "rTauAM", Fdrag*9.0*nu*sqr(rRbEff)/(CAM*pow(limitedAlpha1, 0.75))
    );

    // 圧力勾配を入れずに行列を組む（HbyVs に圧力が混ざらないように）
    fvVectorMatrix VsEqn
    (
        fvm::div(phi, Vs)
      + fvm::SuSp(-fvc::div(phi), Vs)     // 非保存形 (U·∇)Vs にする
      + fvm::Sp(rTauAM, Vs)
    );

    solve(VsEqn == -gradP/(rho1*CAM));

    // ---- 緩和と pEqn に渡す分解 ----
    //   Vs = λ rA (H - gradP/(ρC)) + (1-λ) Vs0 = HbyVs - DVs*gradP
    //   （VsEqn.H() は現在の Vs を使うので、Vs を書き換える前に計算する）
    const volScalarField rAVs("rAVs", 1.0/VsEqn.A());

    HbyVs = lambdaVs*rAVs*VsEqn.H() + (1.0 - lambdaVs)*Vs0;
    HbyVs.correctBoundaryConditions();

    DVs  = lambdaVs*rAVs/(rho1*CAM);
    DVsf = fvc::interpolate(DVs);

    Vs = lambdaVs*Vs + (1.0 - lambdaVs)*Vs0;
    Vs.correctBoundaryConditions();

    phiVs = fvc::flux(HbyVs) - DVsf*fvc::snGrad(p_rgh)*mesh.magSf();
    forAll(phiVs.boundaryField(), patchi)
    {
        if (!phiVs.boundaryField()[patchi].coupled())
        {
            phiVs.boundaryFieldRef()[patchi] = 0.0;
        }
    }

    Info<< "Vs: max |Vs| = " << max(mag(Vs)).value()
        << ", Fdrag min/max = " << min(Fdrag).value() << " / " << max(Fdrag).value()
        << ", max tauAM = " << max(1.0/rTauAM).value() << " s" << endl;
}
