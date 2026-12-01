#pragma once

// How sdpb converts the decimals of its input. Read deep inside the JSON
// parsers, which do not see Solver_Parameters, so sdpb's main sets the flag
// here once, before the SDP is read. Other programs leave it off.

#include <cstdint>

namespace input_digits
{
  struct Flags
  {
    // truncate_input_digits: decimal inputs cut to the working precision +
    // 20 guard digits before GMP converts them
    bool truncate_input_digits = false;
  };

  inline Flags &flags()
  {
    static Flags f;
    return f;
  }

  // Decimal inputs read in full within this scope (the PMP
  // reader: a PMP is converted to an SDP exactly as pmp2sdp converts it, also
  // inside sdpb's resident session)
  struct Full_Input_Digits_Scope
  {
    const bool saved = flags().truncate_input_digits;
    Full_Input_Digits_Scope() { flags().truncate_input_digits = false; }
    ~Full_Input_Digits_Scope() { flags().truncate_input_digits = saved; }
    Full_Input_Digits_Scope(const Full_Input_Digits_Scope &) = delete;
    Full_Input_Digits_Scope &operator=(const Full_Input_Digits_Scope &)
      = delete;
  };
}
