#ifndef SZINSAVER_H
#define SZINSAVER_H

#include <fstream>
#include <iostream>
#include <string>

// Writes an image as read by cli_imagemaker.py: int MAGAS, int SZELES, then the SZELES * MAGAS
// pixel values as float, in the kernel's column-major order.
template <class FP>
inline int datasaver_T(FP const* const szin, int const SZELES, int const MAGAS, std::string const& filename)
{
    std::ofstream wf(filename, std::ios::out | std::ios::binary);
    if (!wf)
    {
        std::cout << "Cannot open file!" << std::endl;
        return 1;
    }

    wf.write((char const*)&MAGAS, sizeof(int));
    wf.write((char const*)&SZELES, sizeof(int));
    for (int i = 0; i < MAGAS * SZELES; i++)
    {
        float const tmp = float(szin[i]);
        wf.write((char const*)&tmp, sizeof(float));
    }
    wf.close();
    if (!wf.good())
    {
        std::cout << "Error occurred at writing time!" << std::endl;
        return 1;
    }
    return 0;
}

#endif // SZINSAVER_H
