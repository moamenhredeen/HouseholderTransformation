cmake_minimum_required(VERSION 3.31)
project(QRHouseHolder)

set(CMAKE_CXX_STANDARD 20)

add_executable(QRHouseHolder main.cpp
        QRDecomposition.cpp
        QRDecomposition.h
)
