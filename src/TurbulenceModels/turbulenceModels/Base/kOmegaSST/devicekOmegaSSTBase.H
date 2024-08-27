/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2022 Upstream CFD GmbH
    Copyright (C) 2017-2023 OpenCFD Ltd.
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
    Foam::kOmegaSSTBase

Description
    Base class implementation of the k-omega-SST turbulence model for
    incompressible and compressible flows.

    Turbulence model described in:
    \verbatim
        Menter, F. R. & Esch, T. (2001).
        Elements of Industrial Heat Transfer Prediction.
        16th Brazilian Congress of Mechanical Engineering (COBEM).
    \endverbatim

    with updated coefficients from
    \verbatim
        Menter, F. R., Kuntz, M., and Langtry, R. (2003).
        Ten Years of Industrial Experience with the SST Turbulence Model.
        Turbulence, Heat and Mass Transfer 4, ed: K. Hanjalic, Y. Nagano,
        & M. Tummers, Begell House, Inc., 625 - 632.
    \endverbatim

    but with the consistent production terms from the 2001 paper as form in the
    2003 paper is a typo, see
    \verbatim
        http://turbmodels.larc.nasa.gov/sst.html
    \endverbatim

    and the addition of the optional F3 term for rough walls from
    \verbatim
        Hellsten, A. (1998).
        Some Improvements in Menter's k-omega-SST turbulence model
        29th AIAA Fluid Dynamics Conference, AIAA-98-2554.
    \endverbatim

    and the optional decay control from:
    \verbatim
        Spalart, P. R. and Rumsey, C. L. (2007).
        Effective Inflow Conditions for Turbulence Models in Aerodynamic
        Calculations
        AIAA Journal, 45(10), 2544 - 2553.
    \endverbatim

    Note that this implementation is written in terms of alpha diffusion
    coefficients rather than the more traditional sigma (alpha = 1/sigma) so
    that the blending can be applied to all coefficients in a consistent
    manner.  The paper suggests that sigma is blended but this would not be
    consistent with the blending of the k-epsilon and k-omega models.

    Also note that the error in the last term of equation (2) relating to
    sigma has been corrected.

    Wall-functions are applied in this implementation by using equations (14)
    to specify the near-wall omega as appropriate.

    The blending functions (15) and (16) are not currently used because of the
    uncertainty in their origin, range of applicability and that if y+ becomes
    sufficiently small blending u_tau in this manner clearly becomes nonsense.

    The default model coefficients are
    \verbatim
        kOmegaSSTBaseCoeffs
        {
            alphaK1         0.85;
            alphaK2         1.0;
            alphaOmega1     0.5;
            alphaOmega2     0.856;
            beta1           0.075;
            beta2           0.0828;
            betaStar        0.09;
            gamma1          5/9;
            gamma2          0.44;
            a1              0.31;
            b1              1.0;
            c1              10.0;
            F3              no;

            // Optional decay control
            decayControl    yes;
            kInf            \<far-field k value\>;
            omegaInf        \<far-field omega value\>;
        }
    \endverbatim

SourceFiles
    kOmegaSSTBase.C

\*---------------------------------------------------------------------------*/

#ifndef devicekOmegaSSTBase_H
#define devicekOmegaSSTBase_H

#include "devicekOmegaSSTBaseExecutor.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class kOmegaSSTBase Declaration
\*---------------------------------------------------------------------------*/

template<class BasicEddyViscosityModel>
class devicekOmegaSSTBase
:
    public BasicEddyViscosityModel
{
protected:

        // Executor associated with deviceWALE. (CPU, GPU, openMP, etc.)
        static devicekOmegaSSTBaseExecutor exec_;
    // Protected Data

        // Model coefficients

            dimensionedScalar alphaK1_;
            dimensionedScalar alphaK2_;

            dimensionedScalar alphaOmega1_;
            dimensionedScalar alphaOmega2_;

            dimensionedScalar gamma1_;
            dimensionedScalar gamma2_;

            dimensionedScalar beta1_;
            dimensionedScalar beta2_;

            dimensionedScalar betaStar_;

            dimensionedScalar a1_;
            dimensionedScalar b1_;
            dimensionedScalar c1_;

            //- Flag to include the F3 term
            Switch F3_;


        // Fields

            //- Wall distance
            //  Note: different to wall distance in parent RASModel
            //  which is for near-wall cells only
            deviceVolScalarField y_;

            //- Turbulent kinetic energy field [m^2/s^2]
            deviceVolScalarField k_;

            //- Specific dissipation rate field [1/s]
            deviceVolScalarField omega_;

            //- Wall distance
            //  Note: different to wall distance in parent RASModel
            //  which is for near-wall cells only
            const volScalarField& yFoam_;

            //- Turbulent kinetic energy field [m^2/s^2]
            volScalarField kFoam_;

            //- Specific dissipation rate field [1/s]
            volScalarField omegaFoam_;

        // Decay control

            //- Flag to include the decay control
            Switch decayControl_;
            dimensionedScalar kInf_;
            dimensionedScalar omegaInf_;


    // Protected Member Functions

        //- Set decay control with kInf and omegaInf
        void setDecayControl(const dictionary& dict);

        virtual tmp<deviceVolScalarField> F1(const deviceVolScalarField& CDkOmega) const;
//        virtual tmp<deviceVolScalarField> F2() const;
//        virtual tmp<deviceVolScalarField> F3() const;
//        virtual tmp<deviceVolScalarField> F23() const;
//
//        //- Return the blended field
//        tmp<deviceVolScalarField> blend
//        (
//            const deviceVolScalarField& F1,
//            const dimensionedScalar& psi1,
//            const dimensionedScalar& psi2
//        ) const
//        {
//            return F1*(psi1 - psi2) + psi2;
//        }
//
//        //- Return the internal blended field
//        tmp<deviceScalarField> blend
//        (
//            const deviceScalarField& F1,
//            const dimensionedScalar& psi1,
//            const dimensionedScalar& psi2
//        ) const
//        {
//            return F1*(psi1 - psi2) + psi2;
//        }
//
//        tmp<deviceVolScalarField> alphaK(const deviceVolScalarField& F1) const
//        {
//            return blend(F1, alphaK1_, alphaK2_);
//        }
//
//        tmp<deviceVolScalarField> alphaOmega(const deviceVolScalarField& F1) const
//        {
//            return blend(F1, alphaOmega1_, alphaOmega2_);
//        }
//
//        tmp<deviceScalarField> beta
//        (
//            const deviceScalarField& F1
//        ) const
//        {
//            return tmp<deviceScalarField>::New
//            (
//                blend(F1, beta1_, beta2_)
//            );
//        }
//
//        tmp<deviceScalarField> gamma
//        (
//            const deviceScalarField& F1
//        ) const
//        {
//            return tmp<deviceScalarField>::New
//            (
//                blend(F1, gamma1_, gamma2_)
//            );
//        }
//
//        virtual void correctNut(const deviceVolScalarField& S2);
//
//        virtual void correctNut();
//
//        //- Return square of strain rate
//        virtual tmp<deviceVolScalarField> S2
//        (
//            const deviceVolTensorField& gradU
//        ) const;
//
//        //- Return k production rate
//        virtual tmp<deviceScalarField> Pk
//        (
//            const deviceScalarField& G
//        ) const;
//
//        //- Return epsilon/k which for standard RAS is betaStar*omega
//        virtual tmp<deviceScalarField> epsilonByk
//        (
//            const deviceVolScalarField& F1,
//            const deviceVolTensorField& gradU
//        ) const;
//
//        //- Return (G/nu)_0
//        virtual tmp<deviceScalarField> GbyNu0
//        (
//            const deviceVolTensorField& gradU,
//            const deviceVolScalarField& S2
//        ) const;
//
//        //- Return G/nu
//        virtual tmp<deviceScalarField> GbyNu
//        (
//            const deviceScalarField& GbyNu0,
//            const deviceScalarField& F2,
//            const deviceScalarField& S2
//        ) const;
//
//        virtual tmp<deviceFvScalarMatrix> kSource() const;
//
//        virtual tmp<deviceFvScalarMatrix> omegaSource() const;
//
//        virtual tmp<deviceFvScalarMatrix> Qsas
//        (
//            const deviceScalarField& S2,
//            const deviceScalarField& gamma,
//            const deviceScalarField& beta
//        ) const;
//

public:

    typedef typename BasicEddyViscosityModel::alphaField alphaField;
    typedef typename BasicEddyViscosityModel::rhoField rhoField;
    typedef typename BasicEddyViscosityModel::transportModel transportModel;


    // Generated Methods

        //- No copy construct
        devicekOmegaSSTBase(const devicekOmegaSSTBase&) = delete;

        //- No copy assignment
        void operator=(const devicekOmegaSSTBase&) = delete;


    // Constructors

        //- Construct from components
        devicekOmegaSSTBase
        (
            const word& type,
            const alphaField& alpha,
            const rhoField& rho,
            const deviceVolVectorField& U,
            const deviceSurfaceScalarField& alphaRhoPhi,
            const deviceSurfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = deviceturbulenceModel::propertiesName
        );


    //- Destructor
    virtual ~devicekOmegaSSTBase() = default;


    // Member Functions

        //- Re-read model coefficients if they have changed
        virtual bool read();

//        //- Return the effective diffusivity for k
//        tmp<deviceVolScalarField> DkEff(const deviceVolScalarField& F1) const
//        {
//            return tmp<deviceVolScalarField>::New
//            (
//                "DkEff",
//                alphaK(F1)*this->nut_ + this->nu()
//            );
//        }
//
//        //- Return the effective diffusivity for omega
//        tmp<deviceVolScalarField> DomegaEff(const deviceVolScalarField& F1) const
//        {
//            return tmp<deviceVolScalarField>::New
//            (
//                "DomegaEff",
//                alphaOmega(F1)*this->nut_ + this->nu()
//            );
//        }
//
        //- Return the turbulence kinetic energy
        virtual tmp<deviceVolScalarField> k() const
        {
            return k_;
        }

        //- Return the turbulence kinetic energy dissipation rate
        virtual tmp<deviceVolScalarField> omega() const
        {
            return omega_;
        }
//
//        //- Solve the turbulence equations and correct the turbulence viscosity
          virtual void correct();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "devicekOmegaSSTBase.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
