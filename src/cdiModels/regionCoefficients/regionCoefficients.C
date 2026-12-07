/*---------------------------------------------------------------------------*\
  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     | www.openfoam.com
    \  /    A nd           |
     \/     M anipulation  |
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

\*---------------------------------------------------------------------------*/

#include "regionCoefficients.H"
#include "zeroGradientFvPatchFields.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::volScalarField Foam::regionCoefficients::makeField
(
    const fvMesh& mesh,
    const word& name,
    const scalar value
)
{
    return volScalarField
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(name, dimless, value),
        zeroGradientFvPatchScalarField::typeName
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionCoefficients::regionCoefficients
(
    const fvMesh& mesh,
    const dictionary& dict,
    const bool electrode
)
:
    eps_(dict.get<scalar>("porosity")),
    diffusionRatio_(dict.getOrDefault<scalar>("diffusionRatio", 1)),
    mic_(dict.getOrDefault<scalar>("microporosity", 0)),
    epsField_(makeField(mesh, "eps", eps_)),
    micField_(makeField(mesh, "mic", mic_)),
    DfField_(makeField(mesh, "Df", eps_*diffusionRatio_))
{
    if (eps_ <= 0 || eps_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "porosity of region " << mesh.name() << " must be in (0, 1], "
            << "not " << eps_ << nl << exit(FatalIOError);
    }
    if (diffusionRatio_ <= 0 || diffusionRatio_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "diffusionRatio of region " << mesh.name() << " must be in "
            << "(0, 1], not " << diffusionRatio_ << nl << exit(FatalIOError);
    }
    if (mic_ < 0 || eps_ + mic_ > 1 + SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "microporosity of region " << mesh.name() << " (" << mic_
            << ") must be in [0, 1 - porosity = " << 1 - eps_ << "]" << nl
            << exit(FatalIOError);
    }
    if (electrode && mic_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The electrode region " << mesh.name() << " needs a positive "
            << "microporosity" << nl << exit(FatalIOError);
    }
    if (!electrode && mic_ > 0)
    {
        FatalIOErrorInFunction(dict)
            << "Region " << mesh.name() << " has a microporosity but is not "
            << "an electrode" << nl << exit(FatalIOError);
    }

    Info<< "    " << mesh.name() << ": eps = " << eps_ << ", D_e/D = "
        << diffusionRatio_ << ", Df = " << Df() << ", mic = " << mic_ << endl;
}


// ************************************************************************* //
