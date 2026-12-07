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

Class
    Foam::electrolyte

Group
    grpCDIModels

Description
    The electrolyte of cdiFoam: any number of dissolved ionic species with
    their valences z_i and free-solution diffusion coefficients D_i. The
    solver does not know the species: it asks this class for their number,
    names and properties, and solves one transport equation for each of them
    (cf. the species of the combustion solvers of OpenFOAM, with
    electroneutrality instead of the inert species).

    Notation of Hemmatifar et al., J. Phys. Chem. C 119 (2015) 24681:
    c_i (c_{M,i}) concentration of the species i in the gap and in the
    macropores, z_i valence, D_i diffusion coefficient, V_T = kT/e thermal
    voltage. The potential phi of the paper is called V here, since phi is
    the face flux in OpenFOAM.

    The ions are dilute and point-like (ideal solution), the macropores and
    the gap are electroneutral: sum_i z_i c_i = 0. Because the species
    equations are solved one by one, the discretisation errors would let
    sum_i z_i c_i drift; neutralise() removes it: all cations and all anions
    are scaled by one factor each, such that the charge of the cations equals
    that of the anions (for a symmetric binary electrolyte this is the
    average of the two concentrations).

Usage
    constant/electrolyteProperties
    \verbatim
    VT      25.85e-3;       // thermal voltage kT/e [V]

    species
    {
        K                   // the name of the species is free: fields are
        {                   // called c.K, cm.K, ...
            z       1;      // valence
            D       1.9e-9; // free-solution diffusion coefficient [m2/s]
            c0      20;     // reference (inlet, initial) concentration
        }                   // [mol/m3]; the uncharged electrode and the
        Cl                  // diagnostics refer to it
        {
            z       -1;
            D       1.9e-9;
            c0      20;
        }
    }
    \endverbatim

SourceFiles
    electrolyte.C

\*---------------------------------------------------------------------------*/

#ifndef electrolyte_H
#define electrolyte_H

#include "dictionary.H"
#include "dimensionedScalar.H"
#include "wordList.H"
#include "scalarList.H"
#include "PtrList.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class electrolyte Declaration
\*---------------------------------------------------------------------------*/

class electrolyte
{
    // Private Data

        //- Thermal voltage kT/e [V]
        const dimensionedScalar VT_;

        //- Names of the species
        wordList names_;

        //- Valences
        scalarList z_;

        //- Free-solution diffusion coefficients [m2/s]
        scalarList D_;

        //- Reference concentrations [mol/m3]
        scalarList c0_;


    // Private Member Functions

        //- No copy construct
        electrolyte(const electrolyte&) = delete;

        //- No copy assignment
        void operator=(const electrolyte&) = delete;


public:

    // Constructors

        //- Construct from the electrolyteProperties dictionary
        explicit electrolyte(const dictionary& dict);


    // Member Functions

        // Access

            //- Number of species
            label size() const { return names_.size(); }

            //- Thermal voltage kT/e [V]
            const dimensionedScalar& VT() const { return VT_; }

            const wordList& names() const { return names_; }

            //- Name of the field c_i of species i
            word cName(const label i) const { return "c." + names_[i]; }

            scalar z(const label i) const { return z_[i]; }
            scalar D(const label i) const { return D_[i]; }
            scalar c0(const label i) const { return c0_[i]; }

            const scalarList& z() const { return z_; }
            const scalarList& D() const { return D_; }
            const scalarList& c0() const { return c0_; }

            //- Sum of the reference concentrations [mol/m3]
            scalar c0Sum() const;

            //- Largest reference concentration [mol/m3]
            scalar c0Max() const;

            //- Index of the species with the given name (-1 if none)
            label find(const word& name) const;


        // Electroneutrality

            //- Charge of the cations minus that of the anions of the values
            //  ci (one per species) [mol/m3]
            scalar charge(const UList<scalar>& ci) const;

            //- Scale cations and anions of ci (one value per species) so
            //  that sum_i z_i ci = 0, keeping the sum of the charge
            //  concentrations; the values stay above cMin
            void neutralise(List<scalar>& ci, const scalar cMin) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
