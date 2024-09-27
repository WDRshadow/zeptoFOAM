#include <chrono>
#include <vector>
#include <algorithm>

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

//macros

#define init_icofoam_bench_vars()\
    duration_vector matrixU{}; \
    duration_vector matrixUpredictor{};\
    duration_vector solveU{}; \
    duration_vector matrixP{}; \
    duration_vector solveP{}; \
    duration_vector PisoLoop{};\
    time_point start;\
    time_point start_piso;\
    time_point end_piso;\
    time_point end_time;\
    duration time_elapsed;\
    duration time_piso;

#define benchmark(vector, expression)\
    start = hrc::now();\
    expression \
    end_time = hrc::now();\
    time_elapsed = end_time - start;\
    vector.push_back(time_elapsed);

#define print_means()\
    std::vector<duration_vector> dv{matrixU,matrixUpredictor,solveU,matrixP,solveP,PisoLoop};\
    duration_vector mean_d;\
    mean_v(mean_d,dv,1);\
    std::cout<<"means [U assembly, Upred assembly, U solve, P assembly, P solve, Piso Loop]"<<std::endl;\
    std::cout<<mean_d<<std::endl;
    