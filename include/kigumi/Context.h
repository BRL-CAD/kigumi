#pragma once

namespace kigumi {

template <class Options>
class Context {
 public:
  explicit Context(Options options) { storage() = options; }

  ~Context() { storage() = bak_; }

  Context(const Context&) = delete;
  Context(Context&&) = delete;
  Context& operator=(const Context&) = delete;
  Context& operator=(Context&&) = delete;

  static const Options& current() { return storage(); }

 private:
  // A local static keeps the TLS initialization function unique across MinGW translation units.
  static Options& storage() {
    static thread_local Options options{};
    return options;
  }

  Options bak_{storage()};
};

}  // namespace kigumi
