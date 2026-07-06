#pragma once

#include <istream>

#include "tree/tree.h"

struct Instance {
    int n = 0;
    Tree t1;
    Tree t2;
};

Instance read_instance(std::istream& in);

