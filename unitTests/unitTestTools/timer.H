/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2016-2022 OpenCFD Ltd.
    Copyright (C) 2022-2023 Cineca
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

Class timer
    A simple class for timing serial programs.

\*---------------------------------------------------------------------------*/

#ifndef TIMER_H
#define TIMER_H

#include <cmath>
#include <chrono>

#define TIMER_CHR std::chrono
#define TIMER_HRC TIMER_CHR::high_resolution_clock
#define TIMER_TIMESPAN TIMER_CHR::duration<Type>

template<typename Type>
class timerTemplate
{
    private:

       TIMER_HRC::time_point time1;
       TIMER_HRC::time_point time2;
       TIMER_TIMESPAN dtime;
       bool timing;

    public:

        timerTemplate():
            time1(TIMER_HRC::now()),
            time2(time1),
            dtime(0),
            timing(false)
        {}

        void tic()
        {
            if (!timing)
            {
                time1 = TIMER_HRC::now();
                timing = true;
            }
            return;
        }

        Type toc()
        {
            if (timing)
            {
                time2 = TIMER_HRC::now();
                dtime = TIMER_CHR::duration_cast
                <
                    TIMER_TIMESPAN
                >
                (time2 - time1);
                timing = false;
            }
            return dtime.count();
        }

        Type toc(int scale)
        {
            return static_cast<Type>
            (
                std::pow(10.0, scale)
            ) * toc();
        }
};

typedef timerTemplate<double> timer;

#endif

// ************************************************************************* //
