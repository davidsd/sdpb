// Used only by interrupted_save.py. Stop this one-process test at the
// creation of a file or just after publishing a file or directory.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void interrupt_save(const char *path)
{
  const char *target = getenv("INTERRUPT_SAVE");
  if(target && strcmp(path, target) == 0)
    raise(SIGKILL);
}

FILE *fopen(const char *path, const char *mode)
{
  FILE *(*open_file)(const char *, const char *) = dlsym(RTLD_NEXT, "fopen");
  FILE *file = open_file(path, mode);
  if(file && mode[0] == 'w')
    interrupt_save(path);
  return file;
}

int rename(const char *from, const char *to)
{
  int (*move)(const char *, const char *) = dlsym(RTLD_NEXT, "rename");
  int result = move(from, to);
  if(result == 0)
    interrupt_save(to);
  return result;
}
