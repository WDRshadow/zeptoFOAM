// Class timer
// A simple class for timing serial programs.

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

