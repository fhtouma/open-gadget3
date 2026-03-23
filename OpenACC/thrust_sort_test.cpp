#include "thrust_sort.hpp"

int main()
{
    int NumPart = 1000;
    int *indexes;
    unsigned long long *keys;
    thrust_device_keys_sort(keys, indexes, NumPart);
}
