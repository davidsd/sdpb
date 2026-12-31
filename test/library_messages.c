// Linux test library for reply_output.py. Use MPI's profiling interface so
// the messages come from every process, including during a request.
#include <mpi.h>
#include <string.h>
#include <unistd.h>

static void message(const char *text)
{
  const size_t size = strlen(text);
  if(write(STDOUT_FILENO, text, size) != (ssize_t)size)
    _exit(2);
}

int MPI_Init_thread(int *argc, char ***argv, int required, int *provided)
{
  message("library starting MPI\n");
  return PMPI_Init_thread(argc, argv, required, provided);
}

int MPI_Bcast(void *buffer, int count, MPI_Datatype datatype, int root,
              MPI_Comm comm)
{
  const int status = PMPI_Bcast(buffer, count, datatype, root, comm);
  const char prefix[] = "{\"center\"";
  if(status == MPI_SUCCESS && datatype == MPI_CHAR
     && count >= (int)sizeof(prefix) - 1
     && memcmp(buffer, prefix, sizeof(prefix) - 1) == 0)
    message("library handling request\n");
  return status;
}
