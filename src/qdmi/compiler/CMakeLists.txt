# Copyright (c) 2023 - 2026 Chair for Design Automation, TUM
# Copyright (c) 2025 - 2026 Munich Quantum Software Company GmbH
# All rights reserved.
#
# SPDX-License-Identifier: MIT
#
# Licensed under the MIT License

set(target ${MQT_CORE_TARGET_NAME}-qdmi-compiler)
add_mqt_core_library(${target} ALIAS_NAME QDMICompiler FORCE_SHARED HIDDEN_VISIBILITY Compiler.cpp)
target_link_libraries(${target} PUBLIC qdmi::qdmi PRIVATE MQTCompilerQDMIAdapter)
add_dependencies(${target} MQT::CoreQDMIDriver)
mqt_llvm_target_disable_rtti(${target})
set_target_properties(
  ${target}
  PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR}" RUNTIME_OUTPUT_DIRECTORY
    "${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR}")

include(GenerateExportHeader)
set(export_header "${CMAKE_CURRENT_BINARY_DIR}/qdmi/mqt_core_compiler_export.h")
generate_export_header(${target} BASE_NAME mqt_core_compiler EXPORT_FILE_NAME "${export_header}")
target_sources(
  ${target}
  PUBLIC
  FILE_SET HEADERS
    BASE_DIRS ${MQT_CORE_INCLUDE_BUILD_DIR} ${CMAKE_CURRENT_BINARY_DIR}
    FILES ${MQT_CORE_INCLUDE_BUILD_DIR}/qdmi/Compiler.h "${export_header}")

# Statically linked LLVM and MLIR symbols must stay private to the compiler.
if(APPLE)
  target_link_options(${target} PRIVATE "LINKER:-exported_symbol,_MQT_*")
elseif(CMAKE_EXECUTABLE_FORMAT STREQUAL "ELF")
  set(exports "${CMAKE_CURRENT_BINARY_DIR}/compiler.map")
  file(CONFIGURE OUTPUT "${exports}" CONTENT "{ global: MQT_*; local: *; };\n")
  target_link_options(${target} PRIVATE "LINKER:--version-script=${exports}")
  set_property(TARGET ${target} APPEND PROPERTY LINK_DEPENDS "${exports}")
endif()
