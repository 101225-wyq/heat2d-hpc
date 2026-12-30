#pragma once
#include <stdexcept>
#include <string>

// Keep checks active in Release builds.
#define CHECK(expr) do { if (!(expr)) throw std::runtime_error( \
    std::string(__FILE__) + ":" + std::to_string(__LINE__) + ": " #expr); } while (false)

template<class Exception, class F>
void must_throw(F call)
{
    try {
        call();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error("expected exception was not thrown");
}
