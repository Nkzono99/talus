/* A program that takes part in the job of talus and writes every frame it gets: one line of frames.jsonl, the
 * values as float64 in PORT.STEP.bin, and the ids of the rows in PORT.STEP.ids.
 * usage: export_receiver NAME DIRECTORY [fail|slow]      fail: end with an error after the first frame
 *                                                       slow: take a second for each frame */
#define _POSIX_C_SOURCE 200809L
#include <cotocoa.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void check(int status, const cotocoa_error *error) {
  if (status < 0) {
    fprintf(stderr, "export_receiver: %s\n", error->message);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}
static FILE *open_file(const char *directory, const char *name, const char *mode) {
  char path[4096];
  snprintf(path, sizeof path, "%s/%s", directory, name);
  FILE *file = fopen(path, mode);
  if (!file) {
    perror(path);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  return file;
}
static void write_frame(const cotocoa_message *message, const char *directory, FILE *list) {
  cotocoa_error error;
  cotocoa_metadata meta;
  cotocoa_array_view view;
  char name[256];
  check(cotocoa_message_metadata(message, &meta, &error), &error);
  check(cotocoa_message_view(message, &view, &error), &error);
  const int64_t rows = view.shape[0], columns = view.ndim > 1 ? view.shape[1] : 1;
  fprintf(list, "{\"port\":\"%s\",\"source\":\"%s\",\"step\":%" PRId64 ",\"time\":%.17g,\"units\":\"%s\",\"time_unit\":\"%s\","
                "\"axis\":\"%s\",\"rows\":%" PRId64 ",\"columns\":[",
          meta.port, meta.source_port, meta.step, meta.time, meta.units, meta.time_unit, meta.axes[0], rows);
  for (int c = 0; cotocoa_message_column(message, c); ++c)
    fprintf(list, "%s\"%s\"", c ? "," : "", cotocoa_message_column(message, c));
  fprintf(list, "]}\n");
  snprintf(name, sizeof name, "%s.%" PRId64 ".bin", meta.port, meta.step);
  FILE *file = open_file(directory, name, "wb");
  for (int64_t i = 0; i < rows; ++i)
    for (int64_t j = 0; j < columns; ++j) {
      const char *at = (const char *)view.data + i * view.strides[0] + (view.ndim > 1 ? j * view.strides[1] : 0);
      const double value = view.dtype == COTOCOA_FLOAT32 ? *(const float *)at : *(const double *)at;
      fwrite(&value, sizeof value, 1, file);
    }
  fclose(file);
  const int64_t *ids = cotocoa_message_ids(message, NULL);
  if (!ids) return;
  snprintf(name, sizeof name, "%s.%" PRId64 ".ids", meta.port, meta.step);
  file = open_file(directory, name, "wb");
  fwrite(ids, sizeof *ids, (size_t)rows, file);
  fclose(file);
}
int main(int argc, char **argv) {
  if (argc < 3) return 2;
  cotocoa_error error;
  cotocoa_context *context;
  cotocoa_message *message;
  int status;
  MPI_Init(NULL, NULL);
  check(cotocoa_open(argv[1], NULL, &context, &error), &error);
  check(cotocoa_receive_alone(context, &error), &error); /* the frames then come in the order of sending */
  FILE *list = open_file(argv[2], "frames.jsonl", "w");
  while ((status = cotocoa_receive(context, NULL, &message, &error)) == COTOCOA_OK) {
    if (argc > 3 && !strcmp(argv[3], "fail")) return 3;
    if (argc > 3) sleep(1);
    write_frame(message, argv[2], list);
    check(cotocoa_complete(message, &error), &error);
    cotocoa_message_release(message);
  }
  check(status, &error);
  fclose(list);
  check(cotocoa_close(context, &error), &error);
  MPI_Finalize();
  return 0;
}
