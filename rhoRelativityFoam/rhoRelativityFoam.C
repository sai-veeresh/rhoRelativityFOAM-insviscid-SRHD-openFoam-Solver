/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2021-2025 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    rhoRelativityFoam

Group
    grpCompressibleSolvers

Description
    Density-based compressible and relativistic  flow solver based on
    central-upwind schemes of Kurganov and Tadmor with
    support for mesh-motion and topology changes.
Additional points 
1. this solver is a base solver for my mfuture endevors for writing solvers in openfoam for astrophysical fluids 
2. if you are using this cite my github 
Thank you 
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "psiThermo.H"
#include "directionInterpolate.H"
#include "dynamicFvMesh.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Density-based compressible  and relativistic flow solver based on"
        " central-upwind schemes of Kurganov and Tadmor with"
        " support for mesh-motion and topology changes."
    );

    #define NO_CONTROL
    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "createTimeControls.H"

   

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    #include "readFluxScheme.H"


    // Courant numbers used to adjust the time-step
    scalar CoNum = 0.0;
    scalar meanCoNum = 0.0;
    
    // Speed of waves 
    const dimensionedScalar cLight("cLight", dimVelocity, ::sqrt(c2.value()));
    const dimensionedScalar b_zero(dimless, Zero);

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "setDeltaT.H" 
        ++runTime;
        mesh.update();



        // --- Directed interpolation of primitive fields onto faces

        surfaceScalarField rho_pos(interpolate(rho, pos));
        surfaceScalarField rho_neg(interpolate(rho, neg));

        surfaceScalarField e_pos(interpolate(e, pos, T.name()));
        surfaceScalarField e_neg(interpolate(e, neg, T.name()));

        surfaceVectorField U_pos(interpolate(U, pos, U.name()));
        surfaceVectorField U_neg(interpolate(U, neg, U.name()));

        surfaceScalarField p_pos(interpolate(p, pos));
        surfaceScalarField p_neg(interpolate(p, neg));
        
        surfaceScalarField W_pos("W_pos", 1.0/sqrt(max(1.0 - magSqr(U_pos)/c2, dimensionedScalar(dimless, 1e-12))));
        surfaceScalarField h_pos("h_pos", 1.0 + (e_pos + p_pos/rho_pos)/c2);
        surfaceScalarField D_pos("D_pos", rho_pos*W_pos);
        surfaceVectorField S_pos("S_pos", rho_pos*h_pos*sqr(W_pos)*U_pos);
        surfaceScalarField tau_pos("tau_pos", rho_pos*h_pos*sqr(W_pos)*c2 - p_pos - D_pos*c2);

        surfaceScalarField W_neg("W_neg", 1.0/sqrt(max(1.0 - magSqr(U_neg)/c2, dimensionedScalar(dimless, 1e-12))));
        surfaceScalarField h_neg("h_neg", 1.0 + (e_neg + p_neg/rho_neg)/c2);
        surfaceScalarField D_neg("D_neg", rho_neg*W_neg);
        surfaceVectorField S_neg("S_neg", rho_neg*h_neg*sqr(W_neg)*U_neg);
        surfaceScalarField tau_neg("tau_neg", rho_neg*h_neg*sqr(W_neg)*c2 - p_neg - D_neg*c2);


        surfaceScalarField phiv_pos("phiv_pos", U_pos & mesh.Sf());
        // Note: extracted out the orientation so becomes unoriented
        phiv_pos.setOriented(false);
        surfaceScalarField phiv_neg("phiv_neg", U_neg & mesh.Sf());
        phiv_neg.setOriented(false);

        volScalarField cs("cs", min(sqrt(max(gamma*p/(rho*hSR)/c2, dimensionedScalar(dimless, 1e-12))), dimensionedScalar(dimless, 1.0 - 1e-6)));
        surfaceScalarField cs_pos(interpolate(cs, pos, T.name()));
        surfaceScalarField bn_pos(phiv_pos/(mesh.magSf()*cLight));   // normal velocity / c
        surfaceScalarField b2_pos(magSqr(U_pos)/c2);                 // v^2 / c^2
        surfaceScalarField lamP_pos
        (
            (
                bn_pos*(1.0 - sqr(cs_pos))+ cs_pos*sqrt((1.0 - b2_pos)*(1.0 - b2_pos*sqr(cs_pos) - sqr(bn_pos)*(1.0 - sqr(cs_pos))))
            )/(1.0 - b2_pos*sqr(cs_pos))
        );
        
        
        surfaceScalarField cs_neg(interpolate(cs, neg, T.name()));
        surfaceScalarField bn_neg(phiv_neg/(mesh.magSf()*cLight));   // normal velocity / c
        surfaceScalarField b2_neg(magSqr(U_neg)/c2);                 // v^2 / c^2
        surfaceScalarField lamP_neg
        (
            (
                bn_neg*(1.0 - sqr(cs_neg))+cs_neg*sqrt((1.0 - b2_neg)*(1.0 - b2_neg*sqr(cs_neg) - sqr(bn_neg)*(1.0 - sqr(cs_neg))))
            )/(1.0 - b2_neg*sqr(cs_neg))
        );

        surfaceScalarField lamM_pos
        (
            (
                bn_pos*(1.0 - sqr(cs_pos)) - cs_pos*sqrt((1.0 - b2_pos)*(1.0 - b2_pos*sqr(cs_pos) - sqr(bn_pos)*(1.0 - sqr(cs_pos))))
            )/(1.0 - b2_pos*sqr(cs_pos))
        );

        surfaceScalarField lamM_neg
        (
            (
                bn_neg*(1.0 - sqr(cs_neg)) - cs_neg*sqrt((1.0 - b2_neg)*(1.0 - b2_neg*sqr(cs_neg) - sqr(bn_neg)*(1.0 - sqr(cs_neg))))
            )/(1.0 - b2_neg*sqr(cs_neg))
        );


        surfaceScalarField ap("ap", max(max(lamP_pos, lamP_neg), b_zero)*cLight*mesh.magSf());
        surfaceScalarField am("am", min(min(lamM_pos, lamM_neg), b_zero)*cLight*mesh.magSf());

        surfaceScalarField a_pos("a_pos", ap/(ap - am));

        surfaceScalarField amaxSf("amaxSf", max(mag(am), mag(ap)));

        surfaceScalarField aSf("aSf", am*a_pos);

        if (fluxScheme == "Tadmor")
        {
            aSf = -0.5*amaxSf;
            a_pos = 0.5;
        }

        surfaceScalarField a_neg("a_neg", 1.0 - a_pos);

        phiv_pos *= a_pos;
        phiv_neg *= a_neg;

        surfaceScalarField aphiv_pos("aphiv_pos", phiv_pos - aSf);
        surfaceScalarField aphiv_neg("aphiv_neg", phiv_neg + aSf);

        // Reuse amaxSf for the maximum positive and negative fluxes
        // estimated by the central scheme
        amaxSf = max(mag(aphiv_pos), mag(aphiv_neg));

        #include "centralCourantNo.H"

        Info<< "Time = " << runTime.timeName() << nl << endl;

        phi = aphiv_pos*D_pos + aphiv_neg*D_neg;

        surfaceVectorField phiU(aphiv_pos*S_pos + aphiv_neg*S_neg);
        // Note: reassembled orientation from the pos and neg parts so becomes
        // oriented
        phiU.setOriented(true);

        surfaceVectorField phiUp(phiU + (a_pos*p_pos + a_neg*p_neg)*mesh.Sf());

        surfaceScalarField phiEp
        (
            "phiEp",
            aphiv_pos*(tau_pos + p_pos)
          + aphiv_neg*(tau_neg + p_neg)
          + aSf*p_pos - aSf*p_neg
        );


        // --- Solve density
        solve(fvm::ddt(D) + fvc::div(phi));

        // --- Solve momentum
        solve(fvm::ddt(S) + fvc::div(phiUp));
        // --- Solve energy
        solve(fvm::ddt(tau) + fvc::div(phiEp));

        // ---- con2prim: recover primitives from D, S, tau (c = 1, gamma-law)
        scalarField& pI   = p.primitiveFieldRef();
        scalarField& rhoI = rho.primitiveFieldRef();
        scalarField& eI   = e.primitiveFieldRef();
        scalarField& WI   = W.primitiveFieldRef();
        scalarField& hI   = hSR.primitiveFieldRef();
        vectorField& UI   = U.primitiveFieldRef();

        label nFloored = 0;
        scalarField& tauI = tau.primitiveFieldRef();
        scalarField& DI = D.primitiveFieldRef();


        forAll(pI, celli)
            {
                const vector Sc   = S[celli];
                const scalar S2   = magSqr(Sc);
                const scalar Dc   = max(D[celli], 1e-12);
                DI[celli]         = Dc;

                // admissible states need (tau + D)^2 >= S^2 + D^2
                const scalar tauMin = S2/(std::sqrt(S2 + sqr(Dc)) + Dc);
                scalar tauc = tau[celli];
                if (tauc < tauMin*(1.0 + 1e-10) + 1e-14)
                {
                    tauc = tauMin*(1.0 + 1e-10) + 1e-14;
                    tauI[celli] = tauc;
                    ++nFloored;
                }

                const scalar Gm = gamma[celli];
                scalar pc = max(pI[celli], 1e-12);
                for (label iter = 0; iter < 100; ++iter)
                    {
                        const scalar Et   = tauc + Dc + pc;
                        const scalar v2   = min(S2/sqr(Et), 1.0 - 1e-12);
                        const scalar Wc = 1.0/std::sqrt(1.0 - v2);
                        const scalar rhoc = Dc/Wc;
                        const scalar epsc = (tauc + Dc*(1.0 - Wc) + pc*(1.0 - sqr(Wc)))/(Dc*Wc);
                        const scalar hc   = 1.0 + epsc + pc/rhoc;
                        const scalar cs2  = Gm*pc/(rhoc*hc);

                        const scalar f    = (Gm - 1.0)*rhoc*epsc - pc;
                        const scalar df   = v2*cs2 - 1.0;

                        const scalar pNew = max(pc - f/df, 1e-12);
                        const scalar err  = mag(pNew - pc)/pNew;
                        pc = pNew;

                         if (err < 1e-10) break;
                    }

    // final state from converged p
                const scalar Et   = tauc + Dc + pc;
                const scalar v2   = min(S2/sqr(Et), 1.0 - 1e-12);
                const scalar Wc   = 1.0/std::sqrt(1.0 - v2);
                const scalar rhoc = Dc/Wc;
                const scalar epsc = (tauc + Dc*(1.0 - Wc) + pc*(1.0 - sqr(Wc)))/(Dc*Wc);

                pI[celli]   = pc;
                rhoI[celli] = rhoc;
                eI[celli]   = epsc;
                WI[celli]   = Wc;
                hI[celli]   = 1.0 + epsc + pc/rhoc;
                UI[celli]   = Sc/Et;
            }

        p.correctBoundaryConditions();
        U.correctBoundaryConditions();
        e.correctBoundaryConditions();
        thermo.correct();
        gamma = thermo.gamma();

        rho.boundaryFieldRef() == psi.boundaryField()*p.boundaryField();

        W   = 1.0/sqrt(1.0 - magSqr(U)/c2);
        hSR = 1.0 + (e + p/rho)/c2;

        D.boundaryFieldRef()   == rho.boundaryField()*W.boundaryField();
        S.boundaryFieldRef()   == rho.boundaryField()*hSR.boundaryField()*sqr(W.boundaryField())*U.boundaryField();
        tau.boundaryFieldRef() == rho.boundaryField()*hSR.boundaryField()*sqr(W.boundaryField())*c2.value()
                                - p.boundaryField() - D.boundaryField()*c2.value();


        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
