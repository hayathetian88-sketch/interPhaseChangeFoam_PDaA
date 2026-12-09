{
    const dimensionedScalar& nu = mixture->nuw();

    // パラメータ（kw とは分ける。PIMPLE 辞書から読む）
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

    // 気泡半径の逆数（ほかで更新していなければ必要）
    limitedAlpha1 = min(max(alpha1, scalar(1e-5)), scalar(1));
    rRb = mixture->rRb(limitedAlpha1)();
    const volScalarField rRbEff("rRbEff", max(rRb, 2.0/dMaxVs));   // R <= dMaxVs/2

    // 圧力勾配（fvSchemes で grad(p_rgh_Vs) か default が必要）
    const volVectorField gradP(fvc::grad(p_rgh, "grad(p_rgh_Vs)"));

    // ---- We と変形による抗力の倍率 F = G(chi)（Moore 1965）、直前の Vs から ----
    if (pimple.firstIter())
    {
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
    }

    // ---- 1/τ_AM = 9 ν rRb² F / C_AM（Levich 48/Re × Moore G）----
    const volScalarField rTauAM("rTauAM", Fdrag*9.0*nu*sqr(rRbEff)/(CAM*pow(limitedAlpha1,0.75)));

    // 圧力勾配を入れずに行列を組む（HbyVs に圧力が混ざらないように）
    fvVectorMatrix VsEqn
    (
        fvm::div(phi, Vs)
      + fvm::SuSp(-fvc::div(phi), Vs)     // 非保存形 (U·∇)Vs にする
      + fvm::Sp(rTauAM, Vs)
    );

    VsEqn.relax();
    solve(VsEqn == -gradP/(rho1*CAM));

    Vt = -gradP/(rho1*CAM);

    // ---- pEqn に渡す分解 Vs = HbyVs - DVs*grad(p_rgh) ----
    {
        const volScalarField rAVs("rAVs", 1.0/VsEqn.A());
        HbyVs = rAVs*VsEqn.H();
        HbyVs.correctBoundaryConditions();
        DVs  = rAVs/(rho1*CAM);
        DVsf = fvc::interpolate(DVs);

        phiVs = fvc::flux(HbyVs) - DVsf*fvc::snGrad(p_rgh)*mesh.magSf();
        forAll(phiVs.boundaryField(), patchi)
        {
            if (!phiVs.boundaryField()[patchi].coupled())
            {
                phiVs.boundaryFieldRef()[patchi] = 0.0;
            }
        }
    }

    Info<< "Vs (frozen M1D): max |Vs| = " << max(mag(Vs)).value()
        << ", Fdrag min/max = " << min(Fdrag).value() << " / " << max(Fdrag).value()
        << ", max tauAM = " << max(1.0/rTauAM).value() << " s" << endl;
}