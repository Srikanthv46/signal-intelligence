/* spectrum_intel analog-video C API: the streaming FieldDemodulator (receivers/analog_vtx) for viewers
 * in other languages (e.g. Python ctypes), built as libsi_video with -DSI_VIDEO_LIB=ON.
 *
 *   si_video* v = si_video_create("{\"center_mhz\": 5740.24, \"line_rate_hz\": 15625.39, \"standard\": \"pal\", ...}",
 *                                 1, &err);                    // a report signal's decoded.fields
 *   size_t rows, cols; const unsigned char *gray, *rgb; const char* meta;
 *   if (si_video_process(v, iq, n, SI_VIDEO_CF32, 61.44e6, 5.75e9, &rows, &cols, &gray, &rgb, &meta) == 1) {
 *       ... gray [rows x cols], rgb [rows x cols x 3] or NULL (no colour), meta: JSON as Python's VideoFrame.meta
 *   }                                                          // pointers valid until the next call / destroy
 *   si_video_destroy(v);
 *
 * One handle per feed; calls on one handle are not thread-safe. The call does not touch any interpreter
 * state (ctypes releases the GIL around it).
 */
#ifndef SPECTRUM_INTEL_C_VIDEO_H
#define SPECTRUM_INTEL_C_VIDEO_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32)
#define SI_VIDEO_API __declspec(dllexport)
#else
#define SI_VIDEO_API __attribute__((visibility("default")))
#endif

typedef struct si_video si_video;

enum si_video_iq_format { SI_VIDEO_CF32 = 0, SI_VIDEO_CI16 = 2 };

/* fields_json: center_mhz, line_rate_hz (required), standard, sync_tip_mhz, bw_mhz, polarity.
 * Returns NULL on error; *error (if not NULL) then receives a message to si_video_free(). */
SI_VIDEO_API si_video* si_video_create(const char* fields_json, int color, char** error);
SI_VIDEO_API void si_video_destroy(si_video* v);
SI_VIDEO_API void si_video_set_color(si_video* v, int on);

/* One IQ block -> 1: a frame, 0: no picture (out of band, too short, no sync), -1: error (*meta_json holds
 * {"error": ...}). Output pointers stay valid until the next call on this handle or its destruction. */
SI_VIDEO_API int si_video_process(si_video* v, const void* iq, size_t n_samples, int format, double sample_rate_hz,
                                  double center_frequency_hz, size_t* rows, size_t* cols, const unsigned char** gray,
                                  const unsigned char** rgb, const char** meta_json);

SI_VIDEO_API void si_video_free(char* p);

#ifdef __cplusplus
}
#endif

#endif /* SPECTRUM_INTEL_C_VIDEO_H */
