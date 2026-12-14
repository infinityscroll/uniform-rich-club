#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "$(uname -s)" in
Darwin) flag=-dynamiclib ;;
*) flag=-shared ;;
esac
"${CXX:-c++}" -std=c++17 -O3 -fPIC -Wall -Wextra "$flag" trades.cpp -o trades.so
"${CXX:-c++}" -std=c++17 -O3 -fPIC -Wall -Wextra "$flag" endpoint.cpp -o endpoint.so
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra census.cpp -o census
