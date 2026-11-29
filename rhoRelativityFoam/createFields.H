/*---------------------------------------------------------------------------*\
/*---------------------------------------------------------------------------*\
Application
    rhoRelativityFoam

Description
    Density-based solver for inviscid special relativistic hydrodynamics
    (SRHD), derived from rhoCentralFoam.

Copyright
    Copyright (C) 2026 Sai Veeresh Bandi

License
    This file is part of rhoRelativityFoam, a derivative work of OpenFOAM.

    rhoRelativityFoam is free software: you can redistribute it and/or
    modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    rhoRelativityFoam is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
    General Public License for more details.
\*---------------------------------------------------------------------------*/
The relativistic solver uses variables :
1. rho = density 
2. U= relativistic velocity 
3. W = lorentz factor 
4. p = pressure
5. tau = relativistic energy 
6. hSR = enthalpy 
 for the speed light we can use this also
 const dimensionedScalar c2 
(
    "c2",
    dimensionSet(0, 2, -2, 0, 0, 0, 0),
    sqr(299792458.0)

);

for turbulence model 
Info<< "Creating turbulence model\n" << endl;
autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);
\*---------------------------------------------------------------------------*/

Info<< "Reading thermophysical properties\n" << endl;

autoPtr<psiThermo> pThermo
(
    psiThermo::New(mesh)
);
psiThermo& thermo = pThermo();

volScalarField& e = thermo.he();
volScalarField& p = thermo.p();



volScalarField gamma
(
    IOobject
    (
        "gamma",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    thermo.gamma()
);

const dimensionedScalar c2
(
    "c2",
    sqr(dimVelocity),
    1.0
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    thermo.rho()
);

volScalarField W
(
    IOobject 
    (
        "W",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    1.0/(sqrt(1.0 - (magSqr(U)/c2)))
);

volScalarField D
(
    IOobject
    (
        "D",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE

    ),
    rho*W
);

volScalarField hSR
(
    IOobject
    (
        "hSR",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    1.0 + (e + p/rho)/c2

);


volVectorField S
(
    IOobject
    (
        "S",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho*hSR*sqr(W)*U
);

volScalarField tau
(
    IOobject
    (
        "tau",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    rho*hSR*sqr(W)*c2 - p - D*c2
);

surfaceScalarField pos
(
    IOobject
    (
        "pos",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("pos", dimless, 1.0)
);

surfaceScalarField neg
(
    IOobject
    (
        "neg",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("neg", dimless, -1.0)
);

surfaceScalarField phi("phi", fvc::flux(D*U));


