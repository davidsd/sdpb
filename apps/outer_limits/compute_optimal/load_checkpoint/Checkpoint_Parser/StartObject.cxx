#include "../Checkpoint_Parser.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
bool Checkpoint_Parser::StartObject()
{
  if(inside)
    {
      if(parsing_generation)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        generation_state.name, "'");
        }
      else if(parsing_threshold)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        threshold_state.name, "'");
        }
      else if(parsing_c_scale)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        c_scale_state.name, "'");
        }
      else if(parsing_yp)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        yp_state.name, "'");
        }
      else if(parsing_b)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        b_state.name, "'");
        }
      else if(parsing_y_transform)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        y_transform_state.name, "'");
        }
      else if(parsing_points)
        {
          SDPB_RUNTIME_ERROR("Invalid input file. Unexpected object start inside '",
                        points_state.name, "'");
        }
      else
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unknown object inside the main object");
        }
    }
  else
    {
      inside = true;
    }
  return true;
}
}
