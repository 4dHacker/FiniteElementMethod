#ifndef DUNE_TIMER_HH
#define DUNE_TIMER_HH

#include <chrono>
#include <utility>

namespace hdnum {

	//! a function getting current value of high resolution clock
auto get_time_stamp()
{
  return std::chrono::high_resolution_clock::now();
}

// compute difference of two time stamps in seconds
// the data type T is that returned by get_time_stamp
template <typename T>
double get_duration_seconds(T start, T stop)
{
  auto duration = stop - start;
  auto dcast = std::chrono::duration_cast<std::chrono::microseconds>(duration).count();
  return dcast / 1e6;
}


/*! \file
    \brief A simple timing class.
*/
class Timer
{
	std::chrono::time_point<std::chrono::high_resolution_clock> tp;
public:
	//! A new timer, start immediately
  Timer () 
	{
	  reset();
	}

	//! Reset timer
	void reset()
	{
		tp = std::chrono::high_resolution_clock::now();
	}

	//! Get elapsed user-time in seconds
	double elapsed () const
  {
		return get_duration_seconds (tp,std::chrono::high_resolution_clock::now());
	}
}; // end class Timer 

} // end namespace

#endif
