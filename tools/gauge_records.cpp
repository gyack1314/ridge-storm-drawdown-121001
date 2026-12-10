#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {
constexpr std::string_view header =
    "case,station,channel,location_m,actual_s,available_s,stage_m,meter_abs_m,revision,issued_controls,flow_m3_s,flow_abs_m3_s";

std::array<std::string_view, 12> fields(std::string_view line) {
    std::array<std::string_view, 12> values;
    for (std::size_t i = 0; i + 1 < values.size(); ++i) {
        const auto comma = line.find(',');
        if (comma == std::string_view::npos) throw std::runtime_error("水情回条缺字段");
        values[i] = line.substr(0, comma);
        line.remove_prefix(comma + 1);
    }
    if (line.find(',') != std::string_view::npos) throw std::runtime_error("水情回条有多余字段");
    values.back() = line;
    return values;
}

double number(std::string_view value) {
    std::size_t count = 0;
    const double result = std::stod(std::string(value), &count);
    if (count != value.size() || !std::isfinite(result)) throw std::runtime_error("无效数值");
    return result;
}

void strip_carriage_return(std::string& line) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
}
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    try {
        const auto cutoff = number(argv[3]);
        std::ifstream input(argv[1]);
        std::string line;
        if (!std::getline(input, line)) throw std::runtime_error("无法读取水情回条");
        strip_carriage_return(line);
        if (line != header) throw std::runtime_error("水情回条表头不符");
        std::cout << line << '\n';
        while (std::getline(input, line)) {
            strip_carriage_return(line);
            const auto row = fields(line);
            if (row[0] != argv[2] || number(row[5]) > cutoff) continue;
            number(row[4]);
            number(row[6]);
            number(row[7]);
            if (!row[10].empty()) {
                number(row[10]);
                number(row[11]);
            }
            std::cout << line << '\n';
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
