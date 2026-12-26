#pragma once

#include <expected>
#include <string>
#include <string_view>
#include <utility>

namespace molecula {

enum class ErrorCode {
    kInvalidArgument,
    kIOError,
};

struct Error {
    ErrorCode code = ErrorCode::kInvalidArgument;
    std::string message;
};

template <class T> using Result = std::expected<T, Error>;

inline Error InvalidArgument(std::string message) {
    return Error{ErrorCode::kInvalidArgument, std::move(message)};
}

inline Error IOError(std::string message) {
    return Error{ErrorCode::kIOError, std::move(message)};
}

inline Error WithContext(Error error, std::string_view prefix, std::string_view suffix = {}) {
    error.message.insert(0, prefix);
    error.message.append(suffix);
    return error;
}

} // namespace molecula
