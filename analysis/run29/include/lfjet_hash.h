#pragma once
#include <openssl/sha.h>
#include <stdexcept>
#include <string>

namespace lfmc
{
inline std::string sha256(const std::string &data)
{
  unsigned char digest[SHA256_DIGEST_LENGTH];
  if (!SHA256(reinterpret_cast<const unsigned char *>(data.data()), data.size(), digest))
    throw std::runtime_error("Cannot compute SHA256");
  const char hex[] = "0123456789abcdef";
  std::string result;
  result.reserve(2 * SHA256_DIGEST_LENGTH);
  for (auto byte : digest)
  {
    result += hex[byte >> 4];
    result += hex[byte & 15];
  }
  return result;
}
}
