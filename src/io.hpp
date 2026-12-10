// Minimal readers for the fixture files: CSV rows and a tiny JSON value tree
// sufficient for station.json / shift.json / the provenance files.
#pragma once

#include <cctype>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ridge {

struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    int column(const std::string& name) const {
        for (std::size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return static_cast<int>(i);
        return -1;
    }
};

inline std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> out;
    std::string cell;
    bool quoted = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        const char ch = line[i];
        if (quoted) {
            if (ch == '"' && i + 1 < line.size() && line[i + 1] == '"') {
                cell.push_back('"');
                ++i;
            } else if (ch == '"') {
                quoted = false;
            } else {
                cell.push_back(ch);
            }
        } else if (ch == '"') {
            quoted = true;
        } else if (ch == ',') {
            out.push_back(cell);
            cell.clear();
        } else if (ch != '\r') {
            cell.push_back(ch);
        }
    }
    out.push_back(cell);
    return out;
}

inline CsvTable read_csv(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open " + path);
    CsvTable table;
    std::string line;
    if (!std::getline(input, line)) return table;
    table.header = split_csv(line);
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        table.rows.push_back(split_csv(line));
    }
    return table;
}

// ---- tiny JSON ----
class Json {
public:
    enum class Type { Null, Bool, Number, String, Array, Object };

    static Json parse(const std::string& text) {
        std::size_t pos = 0;
        Json value = parse_value(text, pos);
        skip_ws(text, pos);
        if (pos != text.size()) throw std::runtime_error("trailing JSON data");
        return value;
    }
    static Json parse_file(const std::string& path) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("cannot open " + path);
        std::stringstream buffer;
        buffer << input.rdbuf();
        return parse(buffer.str());
    }

    Type type() const { return type_; }
    bool is_null() const { return type_ == Type::Null; }
    bool is_object() const { return type_ == Type::Object; }
    bool is_array() const { return type_ == Type::Array; }
    bool is_number() const { return type_ == Type::Number; }

    double number(double fallback = 0.0) const { return type_ == Type::Number ? number_ : fallback; }
    bool boolean() const { return type_ == Type::Bool ? bool_ : false; }
    const std::string& str() const { return string_; }

    bool contains(const std::string& key) const {
        return type_ == Type::Object && object_.count(key) > 0;
    }
    const Json& at(const std::string& key) const {
        static const Json null_value;
        if (type_ != Type::Object) return null_value;
        auto it = object_.find(key);
        return it == object_.end() ? null_value : it->second;
    }
    const std::vector<Json>& array() const { return array_; }
    std::size_t size() const {
        if (type_ == Type::Array) return array_.size();
        if (type_ == Type::Object) return object_.size();
        return 0;
    }
    const std::vector<std::pair<std::string, Json>>& members() const { return members_; }

private:
    Type type_ = Type::Null;
    bool bool_ = false;
    double number_ = 0.0;
    std::string string_;
    std::vector<Json> array_;
    std::map<std::string, Json> object_;
    std::vector<std::pair<std::string, Json>> members_;

    static void skip_ws(const std::string& s, std::size_t& p) {
        while (p < s.size() && std::isspace(static_cast<unsigned char>(s[p]))) ++p;
    }
    static Json parse_value(const std::string& s, std::size_t& p) {
        skip_ws(s, p);
        if (p >= s.size()) throw std::runtime_error("unexpected end of JSON");
        const char ch = s[p];
        if (ch == '{') return parse_object(s, p);
        if (ch == '[') return parse_array(s, p);
        if (ch == '"') {
            Json j;
            j.type_ = Type::String;
            j.string_ = parse_string(s, p);
            return j;
        }
        if (ch == 't' || ch == 'f') {
            Json j;
            j.type_ = Type::Bool;
            if (s.compare(p, 4, "true") == 0) { j.bool_ = true; p += 4; }
            else if (s.compare(p, 5, "false") == 0) { j.bool_ = false; p += 5; }
            else throw std::runtime_error("bad JSON literal");
            return j;
        }
        if (ch == 'n') {
            if (s.compare(p, 4, "null") != 0) throw std::runtime_error("bad JSON literal");
            p += 4;
            return Json{};
        }
        return parse_number(s, p);
    }
    static Json parse_number(const std::string& s, std::size_t& p) {
        std::size_t start = p;
        while (p < s.size() && (std::isdigit(static_cast<unsigned char>(s[p])) || s[p] == '-' ||
                                s[p] == '+' || s[p] == '.' || s[p] == 'e' || s[p] == 'E')) ++p;
        if (start == p) throw std::runtime_error("bad JSON number");
        Json j;
        j.type_ = Type::Number;
        j.number_ = std::strtod(s.substr(start, p - start).c_str(), nullptr);
        return j;
    }
    static std::string parse_string(const std::string& s, std::size_t& p) {
        if (s[p] != '"') throw std::runtime_error("expected string");
        ++p;
        std::string out;
        while (p < s.size() && s[p] != '"') {
            if (s[p] == '\\' && p + 1 < s.size()) {
                ++p;
                switch (s[p]) {
                    case 'n': out.push_back('\n'); break;
                    case 't': out.push_back('\t'); break;
                    case 'r': out.push_back('\r'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case '/': out.push_back('/'); break;
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case 'u': {
                        if (p + 4 >= s.size()) throw std::runtime_error("bad unicode escape");
                        const int code = std::strtol(s.substr(p + 1, 4).c_str(), nullptr, 16);
                        if (code < 0x80) out.push_back(static_cast<char>(code));
                        else out.push_back('?');
                        p += 4;
                        break;
                    }
                    default: out.push_back(s[p]);
                }
            } else {
                out.push_back(s[p]);
            }
            ++p;
        }
        if (p >= s.size()) throw std::runtime_error("unterminated string");
        ++p;
        return out;
    }
    static Json parse_array(const std::string& s, std::size_t& p) {
        Json j;
        j.type_ = Type::Array;
        ++p;
        skip_ws(s, p);
        if (p < s.size() && s[p] == ']') { ++p; return j; }
        while (true) {
            j.array_.push_back(parse_value(s, p));
            skip_ws(s, p);
            if (p >= s.size()) throw std::runtime_error("unterminated array");
            if (s[p] == ',') { ++p; continue; }
            if (s[p] == ']') { ++p; break; }
            throw std::runtime_error("bad array");
        }
        return j;
    }
    static Json parse_object(const std::string& s, std::size_t& p) {
        Json j;
        j.type_ = Type::Object;
        ++p;
        skip_ws(s, p);
        if (p < s.size() && s[p] == '}') { ++p; return j; }
        while (true) {
            skip_ws(s, p);
            const std::string key = parse_string(s, p);
            skip_ws(s, p);
            if (p >= s.size() || s[p] != ':') throw std::runtime_error("expected ':'");
            ++p;
            j.members_.emplace_back(key, parse_value(s, p));
            j.object_[key] = j.members_.back().second;
            skip_ws(s, p);
            if (p >= s.size()) throw std::runtime_error("unterminated object");
            if (s[p] == ',') { ++p; continue; }
            if (s[p] == '}') { ++p; break; }
            throw std::runtime_error("bad object");
        }
        return j;
    }
};

}  // namespace ridge
