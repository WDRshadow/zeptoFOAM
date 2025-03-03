#include <chrono>
#include <vector>
#include <algorithm>
#include <functional>

//typedefs
typedef std::chrono::high_resolution_clock hrc;
typedef std::chrono::time_point<hrc> time_point;
typedef std::chrono::duration<double,std::milli> duration;
#define duration_cast std::chrono::duration_cast<double,std::milli>
typedef std::vector<duration> duration_vector;


// template<typename T>
const duration mean(const std::vector<duration>& v, int offset = 0){
    duration _r(0.0);

    for (auto iter = v.begin()+offset; iter< v.end(); iter++)
    {
        _r += *iter;
    };
    return _r/(v.size()-offset);

};

template <typename Rep, typename Period>
std::ostream& operator<<(std::ostream& os, const std::chrono::duration<Rep,Period>& d) {
    os << d.count();
    return os;
}

//template <typename Rep, typename Period>
std::ostream& operator<<(std::ostream& os, const duration_vector& durations) {
    os << "[";
    for (size_t i = 0; i < durations.size(); ++i) {
        // Print each duration as double in seconds (or any unit you prefer)
        os << durations[i].count()<< " ms";
        if (i != durations.size() - 1) {
            os << ", ";  // Add a comma between elements
        }
    }
    os << "]";
    return os;
}

template<typename T>
void mean_v(std::vector<T>& mean_vector,std::vector<std::vector<T>>& vs,int offset)
{
    for (auto v : vs)
    {
        mean_vector.push_back(mean(v,offset));
    }

}

const duration benchmark(uint sample_size, const std::function<void()>&& f){

    auto start = hrc::now();
    for (size_t i = 0; i < sample_size; i++)
    {
        f();
    }
    auto end = hrc::now();

    const duration time_elapsed = end - start;
    return time_elapsed;
}

const duration benchmark( const std::function<void()>&& f){

    auto start = hrc::now();
    f();
    auto end = hrc::now();

    const duration time_elapsed = end - start;
    return time_elapsed;
}

#define INITBENCH()\
    time_point macro_start;\
    time_point macro_end;

#define BENCHMARK(time_elapsed,expression) \
    macro_start = hrc::now();\
    expression \
    macro_end = hrc::now();\
    time_elapsed = macro_end - macro_start;

