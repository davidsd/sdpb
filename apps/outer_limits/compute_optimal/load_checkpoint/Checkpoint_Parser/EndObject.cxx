#include "../Checkpoint_Parser.hxx"
#include "sdpb/sdpb_util/assert.hxx"

namespace Sdpb
{
bool Checkpoint_Parser::EndObject(rapidjson::SizeType)
{
  if(inside)
    {
      if(parsing_generation)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            generation_state.name, "'");
        }
      else if(parsing_threshold)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            threshold_state.name, "'");
        }
      else if(parsing_c_scale)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            c_scale_state.name, "'");
        }
      else if(parsing_yp)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            yp_state.name, "'");
        }
      else if(parsing_b)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            b_state.name, "'");
        }
      else if(parsing_y_transform)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            y_transform_state.name, "'");
        }
      else if(parsing_points)
        {
          SDPB_RUNTIME_ERROR(
            "Invalid input file. Unexpected object ending inside '",
            points_state.name, "'");
        }
      else
        {
          inside = false;
        }
    }
  else
    {
      SDPB_RUNTIME_ERROR("Invalid input file. "
                    "Unexpected object ending outside of the main object");
    }
  return true;
}
}
