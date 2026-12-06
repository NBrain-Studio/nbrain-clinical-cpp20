#pragma once
// NBrain Clinical AI C++20 Single-Header Library (v1.0.0)
// Author: Eng. Nadeem Mohamed Badr El-Din (https://nadeembadr.com/about/) & NBrain (https://nbra.in/)
// Provides DICOM Part-10 PHI Scrubbing, Float64 MedCore CephTrace Angles, and Saudi/UAE ID Luhn Checks.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace nbrain::clinical {

struct Point2D {
    double x{};
    double y{};
};

inline bool luhn_valid(std::string_view digits) {
    if (digits.empty()) return false;
    int sum = 0;
    bool dbl = false;
    for (std::size_t idx = digits.size(); idx-- > 0;) {
        char c = digits[idx];
        if (c < '0' || c > '9') return false;
        int d = c - '0';
        if (dbl) {
            d *= 2;
            if (d > 9) d -= 9;
        }
        sum += d;
        dbl = !dbl;
    }
    return (sum % 10) == 0;
}

inline bool validate_saudi_id(std::string_view id) {
    if (id.size() != 10 || (id[0] != '1' && id[0] != '2')) return false;
    return luhn_valid(id);
}

inline bool validate_emirates_id(std::string_view raw) {
    std::string clean;
    clean.reserve(15);
    for (char c : raw) {
        if (c != '-') clean.push_back(c);
    }
    if (clean.size() != 15 || clean.rfind("784", 0) != 0) return false;
    return luhn_valid(clean);
}

inline double angle_vertex_deg(Point2D a, Point2D v, Point2D c) {
    double v1x = a.x - v.x, v1y = a.y - v.y;
    double v2x = c.x - v.x, v2y = c.y - v.y;
    double n1 = std::hypot(v1x, v1y);
    double n2 = std::hypot(v2x, v2y);
    if (n1 == 0.0 || n2 == 0.0) return 0.0;
    double cos_v = std::clamp((v1x * v2x + v1y * v2y) / (n1 * n2), -1.0, 1.0);
    constexpr double kRadToDeg = 57.2957795130823208768;
    return std::acos(cos_v) * kRadToDeg;
}

inline std::size_t scrub_dicom_part10_inplace(std::vector<std::uint8_t>& buf) {
    if (buf.size() < 132 || std::memcmp(buf.data() + 128, "DICM", 4) != 0) return 0;
    static const std::unordered_set<std::uint32_t> phi_tags = {
        0x00080020u, 0x00080021u, 0x00080023u, 0x00080030u, 0x00080050u,
        0x00080080u, 0x00080081u, 0x00080090u, 0x00081048u, 0x00081070u,
        0x00100010u, 0x00100020u, 0x00100030u, 0x00100032u, 0x00100040u,
        0x00101000u, 0x00101040u, 0x00102154u, 0x00104000u
    };
    auto is_long_vr = [](char a, char b) {
        return (a=='O' && (b=='B'||b=='D'||b=='F'||b=='L'||b=='W')) ||
               (a=='S' && b=='Q') || (a=='U' && (b=='C'||b=='N'||b=='R'||b=='T'));
    };
    std::size_t pos = 132, scrubbed = 0;
    while (pos + 8 <= buf.size()) {
        std::uint16_t grp = static_cast<std::uint16_t>(buf[pos] | (buf[pos+1] << 8));
        std::uint16_t elm = static_cast<std::uint16_t>(buf[pos+2] | (buf[pos+3] << 8));
        std::uint32_t tag = (static_cast<std::uint32_t>(grp) << 16) | elm;
        if (tag == 0x7FE00010u) break;
        char v0 = static_cast<char>(buf[pos+4]), v1 = static_cast<char>(buf[pos+5]);
        std::size_t vlen = 0, vstart = 0;
        if (is_long_vr(v0, v1)) {
            if (pos + 12 > buf.size()) break;
            std::uint32_t raw_len = static_cast<std::uint32_t>(buf[pos+8]) | (static_cast<std::uint32_t>(buf[pos+9]) << 8)
                | (static_cast<std::uint32_t>(buf[pos+10]) << 16) | (static_cast<std::uint32_t>(buf[pos+11]) << 24);
            if (raw_len == 0xFFFFFFFFu) break;
            vlen = raw_len;
            vstart = pos + 12;
        } else {
            vlen = static_cast<std::size_t>(buf[pos+6] | (buf[pos+7] << 8));
            vstart = pos + 8;
        }
        if (vstart + vlen > buf.size()) break;
        if (phi_tags.count(tag) && vlen > 0) {
            const char* mask = (v0 == 'D' && v1 == 'A') ? "19000101" : "REDACTED";
            std::size_t mlen = std::strlen(mask);
            for (std::size_t i = 0; i < vlen; ++i) {
                buf[vstart + i] = static_cast<std::uint8_t>(i < mlen ? mask[i] : ' ');
            }
            ++scrubbed;
        }
        pos = vstart + vlen;
    }
    return scrubbed;
}

} // namespace nbrain::clinical
