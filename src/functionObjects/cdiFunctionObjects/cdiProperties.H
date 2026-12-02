/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
     \\/     M anipulation  |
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

Class
    Foam::functionObjects::cdiProperties

Description
    Parameters shared by the CDI function objects. Read from
    constant/transportProperties and constant/electrochemicalProperties (the
    files used by cdiFoam); every entry can be overridden in the dictionary of
    the function object.

    transportProperties:          Pmi Pma  and optional  c0 W thickness mtot Mw
    electrochemicalProperties:    VT Mu
\*---------------------------------------------------------------------------*/

#ifndef cdiProperties_H
#define cdiProperties_H

#include "IOdictionary.H"
#include "fvMesh.H"
#include "Time.H"
#include "dimensionedScalar.H"
#include "physicoChemicalConstants.H"

namespace Foam
{
namespace functionObjects
{

struct cdiProperties
{
    scalar Pmi = 0.3;          // micropore porosity p_m
    scalar Pma = 0.4;          // macropore porosity p_M
    scalar c0 = 20;            // inlet concentration [mol/m3]
    scalar W = 0.02;           // electrode width [m]
    scalar thickness = 2e-4;   // z-extent of the 2D mesh [m]
    scalar mtot = 1.42e-3;     // dry mass of both electrodes [kg]
    scalar Mw = 74.55e-3;      // salt molar mass [kg/mol]
    scalar VT = 25.85e-3;      // thermal voltage [V]
    scalar Mu = 1.5;           // non-electrostatic adsorption parameter

    // Faraday constant [C/mol] (OpenFOAM physicoChemical constants)
    scalar F = constant::physicoChemical::F.value();

    void read(const fvMesh& mesh, const dictionary& fo)
    {
        IOdictionary tp
        (
            IOobject
            (
                "transportProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        IOdictionary ec
        (
            IOobject
            (
                "electrochemicalProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );

        // required entries: function-object dictionary, else the case files
        auto required = [&](const word& key, const dictionary& d) -> scalar
        {
            if (fo.found(key))
            {
                return fo.get<scalar>(key);
            }

            return dimensionedScalar(key, dimless, d).value();
        };
        // optional entries: function-object dictionary, case file, default
        auto optional = [&](const word& key, scalar def) -> scalar
        {
            if (fo.found(key))
            {
                return fo.get<scalar>(key);
            }

            return tp.lookupOrDefault<scalar>(key, def);
        };

        Pmi = required("Pmi", tp);
        Pma = required("Pma", tp);
        VT  = required("VT", ec);
        Mu  = required("Mu", ec);

        c0        = optional("c0", c0);
        W         = optional("W", W);
        thickness = optional("thickness", thickness);
        mtot      = optional("mtot", mtot);
        Mw        = optional("Mw", Mw);
    }
};

} // End namespace functionObjects
} // End namespace Foam

#endif
