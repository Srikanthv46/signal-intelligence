/* HDZero live decoder C API (bench, interim): libhdz_live, for viewers through Python ctypes.
 *
 *   hdz_live* d = hdz_live_create(5658.0435e6, "/path/hdz_replay", "/path/xor_table.npy", 1, 1, &err);
 *   const unsigned char *rgb, *luma; const char* meta;
 *   if (hdz_live_process(d, iq, n, 61.44e6, 5652e6, &rgb, &luma, &meta) == 1) { ... 720 x 960 x 3, 720 x 960 }
 *   hdz_live_destroy(d);
 *
 * repair: 0 off, 1 fast, 2 full. guide: time guidance from the recent pictures. Pixels come from hdz_replay run as a
 * separate process (--serve). One handle per feed; not thread-safe per handle; touches no interpreter state.
 */
#ifndef HDZ_LIVE_H
#define HDZ_LIVE_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
#define HDZ_API __attribute__((visibility("default")))
typedef struct hdz_live hdz_live;
HDZ_API hdz_live* hdz_live_create(double carrier_hz, const char* replay_path, const char* xor_npy_path, int repair,
                                  int guide, char** error);
/* iq: interleaved float32 I/Q, n complex samples. 1: picture, 0: none in this block, -1: error (meta = message). */
HDZ_API int hdz_live_process(hdz_live* d, const float* iq, size_t n, double fs, double fc, const unsigned char** rgb,
                             const unsigned char** luma, const char** meta_json);
HDZ_API void hdz_live_reset(hdz_live* d);
HDZ_API void hdz_live_destroy(hdz_live* d);
HDZ_API void hdz_live_free(char* p);
#ifdef __cplusplus
}
#endif
#endif
