#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
struct ControllerState {
    std::string phase = "accepted-N25-S17";
    int version = 1;
    std::string receipt = "-";
    std::string hydraulic_command = "accepted-N25-S17";
    std::string hydraulic_receipt = "-";

    void print() const {
        std::cout << "配置 " << phase << " 阶段 " << version << " 接受请求 " << receipt
                  << " 水工闸令 " << hydraulic_command << " 闸令回条 " << hydraulic_receipt << '\n';
    }

    bool load(const std::filesystem::path& path) {
        std::ifstream reader(path);
        if (!reader) return !std::filesystem::exists(path);
        return static_cast<bool>(reader >> phase >> version >> receipt >> hydraulic_command >> hydraulic_receipt);
    }

    bool save(const std::filesystem::path& path) const {
        auto pending = path;
        pending += ".tmp";
        std::ofstream writer(pending);
        writer << phase << ' ' << version << ' ' << receipt << ' ' << hydraulic_command << ' ' << hydraulic_receipt << '\n';
        writer.close();
        if (!writer) return false;
        std::filesystem::rename(pending, path);
        return true;
    }
};
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    try {
        const std::filesystem::path state_path = argv[1];
        ControllerState state;
        if (!state.load(state_path)) return 3;

        const std::string operation = argv[2];
        if (operation == "read" && argc == 3) {
            state.print();
            return 0;
        }
        if (operation != "stage" || argc != 8) return 2;
        const std::string desired = argv[3];
        const std::string request = argv[4];
        const std::string physical = argv[7];
        if (request.empty() || request == "-" || request.find_first_of(" \t\r\n") != std::string::npos) return 2;

        if (state.receipt == request || state.hydraulic_receipt == request) {
            const auto& recorded = state.hydraulic_receipt == request ? state.hydraulic_command : state.phase;
            if (desired != recorded) return 8;
            state.print();
            return 0;
        }
        if (std::stoi(argv[5]) != state.version || std::stoi(argv[6]) != state.version + 1) return 9;

        const bool initial = state.phase == "accepted-N25-S17";
        const bool moved_gate = desired == "south-cut" || desired == "south-hold";
        const bool road_ack = desired == "road-clear-ack" || desired == "road-held-ack";
        const bool after_gate = state.phase == "south-cut" || state.phase == "south-hold";
        if (!(initial && moved_gate) && !(after_gate && road_ack)) return 8;
        if (physical == "stayed") return 75;
        if (physical != "moved" && physical != "moved-no-reply") return 2;

        state.phase = desired;
        state.receipt = request;
        ++state.version;
        if (moved_gate) {
            state.hydraulic_command = desired;
            state.hydraulic_receipt = request;
        }
        if (!state.save(state_path)) return 3;
        if (physical == "moved-no-reply") return 75;
        state.print();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
