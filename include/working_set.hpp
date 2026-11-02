// working_set.hpp
#ifndef WORKING_SET_HPP
#define WORKING_SET_HPP

#include <array>
#include <cstddef>
#include "status.hpp"

template <int N_MAX, int M_MAX>
class WorkingSet {
    static_assert(N_MAX > 0 && M_MAX > 0, "both dimension need to be positive");

    private:
        std::array<int, N_MAX> idx_list{}; //maximum size of variables
        std::array<bool, M_MAX> flags{}; //maximum size of constraints
        int count = 0;

    public:
        int size() const { return count; }
        Status add_to_set(int index);
        Status remove_from_set(int pos);
        Status clear_set();
        Status at(int pos, int& index_out) const;


    
};
template <int N_MAX, int M_MAX>
Status WorkingSet<N_MAX, M_MAX>::add_to_set(int index) {
    Status s = Status::Fail;
    if (index < 0 || index >= M_MAX || count == N_MAX) {
        s = Status::OutOfBounds;
    } else {
        if (flags[static_cast<std::size_t>(index)] == true) {
            s = Status::AlreadyInSet;
        } else {
            idx_list[static_cast<std::size_t>(count)] = index;
            flags[static_cast<std::size_t>(index)] = true;
            ++count;
            s = Status::Ok;
        }
        
    }
    return s;
}

template <int N_MAX, int M_MAX>
Status WorkingSet<N_MAX, M_MAX>::remove_from_set(int pos) {
    Status s = Status::Fail;
    if (pos < 0  || pos >= count) {
        s = Status::OutOfBounds;
    } else {
        const int index = idx_list[static_cast<std::size_t>(pos)];
        flags[static_cast<std::size_t>(index)] = false;
        // shift values after pos to left
        for (int i = pos; i < count - 1; ++i) {
            idx_list[static_cast<std::size_t>(i)] = idx_list[static_cast<std::size_t>(i + 1)];
        }
        --count;
        s = Status::Ok;
    }
    return s;
}

template <int N_MAX, int M_MAX>
Status WorkingSet<N_MAX, M_MAX>::at(int pos, int& index_out) const {
    Status s = Status::Fail;
    if (pos < 0  || pos >= count) {
        s = Status::OutOfBounds;
    } else {
        index_out = idx_list[static_cast<std::size_t>(pos)];
        s = Status::Ok;
    }
    return s;
}

#endif