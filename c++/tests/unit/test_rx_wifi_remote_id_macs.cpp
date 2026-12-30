// wifi droneid::remote_id_macs == python receivers/wifi/droneid.remote_id_macs: every frame, not only the kept ppdus.
#include <doctest/doctest.h>

#include <string>
#include <vector>

#include "receivers/wifi/droneid.hpp"

using si::Json;

TEST_CASE("identity: wifi remote_id_macs cover every frame") {
  std::vector<Json> macs(300, Json{{"ta", "70:70:70:00:00:01"}, {"bssid", "70:70:70:00:00:01"}});
  macs.push_back(Json{{"ta", "60:60:1F:AA:BB:DD"}, {"bssid", "60:60:1f:aa:bb:dd"}, {"remote_id", {{"x", 1}}}});
  std::vector<const Json*> mp;
  for (const auto& m : macs) mp.push_back(&m);
  CHECK(si::rx::wifi::droneid::remote_id_macs(mp) == std::vector<std::string>{"60:60:1f:aa:bb:dd"});
}
