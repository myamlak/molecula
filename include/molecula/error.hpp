#pragma once

#include <expected>
#include <string>
#include <string_view>
#include <utility>

/// \defgroup molecula-core Core error handling
/// The error-as-value types shared by every component.
/// \{
namespace molecula {

/// The category of a failed result.
/// \ingroup molecula-core
enum class ErrorCode {
    /// A caller argument or stored object does not satisfy the operation's
    /// contract (a shape, range, symmetry or consistency error).
    kInvalidArgument,
    /// A required file or stream could not be read.
    kIOError,
    /// A numerical computation broke down or overflowed on otherwise valid
    /// input (for example an eigensolver failure or a finite-input overflow).
    kNumericalFailure,
    /// The requested object or geometry is outside the supported surface
    /// (for example a point group the detector does not name).
    kUnsupported,
};

/// A failed result: a category and a human-readable message.
/// \ingroup molecula-core
struct Error {
    /// The failure category.
    ErrorCode code = ErrorCode::kInvalidArgument;
    /// The diagnostic text (English, no trailing newline).
    std::string message;
};

/// The result type of every fallible molecula operation.
/// \tparam T The value type of a successful result.
/// \ingroup molecula-core
template <class T> using Result = std::expected<T, Error>;

/// Builds an Error with code kInvalidArgument.
/// \param message The diagnostic text.
/// \returns The error value.
/// \ingroup molecula-core
inline Error InvalidArgument(std::string message) {
    return Error{ErrorCode::kInvalidArgument, std::move(message)};
}

/// Builds an Error with code kIOError.
/// \param message The diagnostic text.
/// \returns The error value.
/// \ingroup molecula-core
inline Error IOError(std::string message) {
    return Error{ErrorCode::kIOError, std::move(message)};
}

/// Builds an Error with code kNumericalFailure.
/// \param message The diagnostic text.
/// \returns The error value.
/// \ingroup molecula-core
inline Error NumericalFailure(std::string message) {
    return Error{ErrorCode::kNumericalFailure, std::move(message)};
}

/// Builds an Error with code kUnsupported.
/// \param message The diagnostic text.
/// \returns The error value.
/// \ingroup molecula-core
inline Error Unsupported(std::string message) {
    return Error{ErrorCode::kUnsupported, std::move(message)};
}

/// Prepends and appends context around an existing error message, keeping
/// its code.
/// \param error The error to wrap.
/// \param prefix Text inserted at the start of the message.
/// \param suffix Text appended at the end of the message.
/// \returns The wrapped error.
/// \ingroup molecula-core
inline Error WithContext(Error error, std::string_view prefix, std::string_view suffix = {}) {
    error.message.insert(0, prefix);
    error.message.append(suffix);
    return error;
}

} // namespace molecula

/// \}
