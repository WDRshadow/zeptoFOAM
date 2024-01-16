#include <iostream>
#include <fstream>
#include <string>

class timeStep
{

};


int main(int argc, char** argv)
{
    std::fstream newfile;
    newfile.open(argv[1], std::ios::in);
    if (newfile.is_open())
    {
        std::string tp;
        while(std::getline(newfile, tp))
        {
            std::cout << tp << "\n";
        }
        newfile.close();
    }
    return 0;
}
