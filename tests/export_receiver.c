/* A program that takes part in the job of talus and writes every frame it gets: one line of frames.jsonl, the
 * values as float64 in PORT.STEP.bin, and the ids of the rows in PORT.STEP.ids. When talus asks for a field, it
 * answers, and adds the question to frames.jsonl.
 * usage: export_receiver NAME DIRECTORY [MODE]
 *   fail: end with an error after the first frame    slow: take a second for each frame
 *   zero, steady, wave, broken: the fields that answer() gives; those of a wave change with time */
#define _POSIX_C_SOURCE 200809L
#include <cotocoa.h>
#include <inttypes.h>
#include <math.h>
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
static double *places; /* x, y, z of every node, from the port `mesh`; talus sends it before it asks */
static int64_t nodes;
static void keep_mesh(const cotocoa_message *message, const cotocoa_array_view *view) {
  const int64_t *ids = cotocoa_message_ids(message, NULL);
  nodes = view->shape[0];
  places = malloc((size_t)nodes * 3 * sizeof *places);
  for (int64_t i = 0; i < nodes; ++i)
    for (int c = 0; cotocoa_message_column(message, c); ++c) {
      const char *name = cotocoa_message_column(message, c);
      if (strlen(name) == 1 && name[0] >= 'x' && name[0] <= 'z')
        places[3 * ids[i] + name[0] - 'x'] =
            *(const double *)((const char *)view->data + i * view->strides[0] + c * view->strides[1]);
    }
}
/* tests/data_export.py has the same formulas. */
static void answer(cotocoa_message *message, const char *mode, FILE *list) {
  cotocoa_error error;
  cotocoa_metadata meta;
  check(cotocoa_message_metadata(message, &meta, &error), &error);
  int64_t count;
  check(cotocoa_message_positions(message, 0, 0, NULL, &count, &error), &error);
  double *values = calloc((size_t)count, sizeof *values), *at = calloc((size_t)count, sizeof *at);
  check(cotocoa_message_positions(message, 0, count, at, &count, &error), &error);
  fprintf(list, "{\"asked\":\"%s\",\"step\":%" PRId64 ",\"time\":%.17g,\"units\":\"%s\",\"axis\":\"%s\",\"dimensions\":%d,\"size\":%" PRId64 "}\n",
          meta.port, meta.step, meta.time, meta.units, meta.grid_axes[0], meta.ndim, count);
  const double wave = strcmp(mode, "wave") ? 0 : 1, strength = strcmp(mode, "zero") ? 1 : 0;
  const double t = meta.time, swing = wave ? cos(9 * t) : 1;
  if (!strcmp(meta.port, "potential")) {
    if (count != nodes) exit(4);
    for (int64_t i = 0; i < count; ++i)
      values[i] = strength * (wave * .3 * sin(6.283185307179586 * places[3 * i] - 9 * t) - .5 * swing * places[3 * i + 2]);
  } else {
    const double e0[] = {.3 * swing, -.2, .5 * swing}, b0[] = {.5, 0, -.4 * swing};
    for (int64_t i = 0; i < count; ++i) values[i] = strength * (strcmp(meta.port, "e0") ? b0 : e0)[(int)at[i]];
  }
  if (!strcmp(mode, "broken") && meta.step == 2) values[0] = NAN;
  const cotocoa_array_view view = cotocoa_view_f64(values, meta.ndim, meta.shape, COTOCOA_ORDER_C);
  check(cotocoa_reply(message, &view, &error), &error);
  free(values);
  free(at);
}
static void write_frame(const cotocoa_message *message, const char *directory, FILE *list) {
  cotocoa_error error;
  cotocoa_metadata meta;
  cotocoa_array_view view;
  char name[256];
  check(cotocoa_message_metadata(message, &meta, &error), &error);
  check(cotocoa_message_view(message, &view, &error), &error);
  if (!strcmp(meta.port, "mesh")) keep_mesh(message, &view);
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
    const char *mode = argc > 3 ? argv[3] : "";
    cotocoa_metadata meta;
    if (!strcmp(mode, "fail")) return 3;
    if (!strcmp(mode, "slow")) sleep(1);
    check(cotocoa_message_metadata(message, &meta, &error), &error);
    if (meta.kind == COTOCOA_INPUT) answer(message, mode, list);
    else write_frame(message, argv[2], list);
    check(cotocoa_complete(message, &error), &error);
    cotocoa_message_release(message);
  }
  check(status, &error);
  fclose(list);
  check(cotocoa_close(context, &error), &error);
  MPI_Finalize();
  return 0;
}
