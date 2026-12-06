#include "nbrain/clinical.hpp"
#include <cassert>
#include <iostream>

int main() {
    using namespace nbrain::clinical;
    assert(validate_saudi_id("1000000008"));
    assert(!validate_saudi_id("1000000001"));
    assert(validate_emirates_id("784-1998-1234567-8"));
    assert(!validate_emirates_id("784-1998-1234567-0"));

    double sna = angle_vertex_deg({100.0, 100.0}, {170.0, 95.0}, {178.0, 155.0});
    assert(sna > 75.0 && sna < 100.0);

    std::vector<std::uint8_t> dcm(128, 0);
    const char* magic = "DICM";
    dcm.insert(dcm.end(), magic, magic + 4);
    auto append_elem = [&](std::uint16_t g, std::uint16_t e, const char* vr, std::string_view v) {
        dcm.push_back(static_cast<std::uint8_t>(g & 0xFF)); dcm.push_back(static_cast<std::uint8_t>(g >> 8));
        dcm.push_back(static_cast<std::uint8_t>(e & 0xFF)); dcm.push_back(static_cast<std::uint8_t>(e >> 8));
        dcm.push_back(static_cast<std::uint8_t>(vr[0])); dcm.push_back(static_cast<std::uint8_t>(vr[1]));
        dcm.push_back(static_cast<std::uint8_t>(v.size() & 0xFF)); dcm.push_back(static_cast<std::uint8_t>(v.size() >> 8));
        for (char c : v) dcm.push_back(static_cast<std::uint8_t>(c));
    };
    append_elem(0x0010, 0x0010, "PN", "DOE^JANE");
    append_elem(0x0010, 0x0030, "DA", "19900101");
    assert(scrub_dicom_part10_inplace(dcm) == 2);
    std::cout << "All C++20 clinical tests passed (SNA=" << sna << ")\n";
    return 0;
}
