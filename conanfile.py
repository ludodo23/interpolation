from conan import ConanFile
from conan.tools.files import copy
from conan.tools.cmake import cmake_layout, CMake, CMakeToolchain, CMakeDeps
from conan.tools.build import check_min_cppstd
from pathlib import Path


class InterpolationConan(ConanFile):
    name = "interpolation"
    package_type = "header-library"
    license = "CECILL-C"
    url = "https://github.com/ludodo23/interpolation"
    homepage = url
    description = "Header-only C++14 scientific interpolation library"
    topics = ("interpolation", "numerical-methods", "scientific-computing")

    settings = "os", "arch", "compiler", "build_type"

    exports_sources = "include/*", "include/interpolation/*", "tests/*", "cmake/*", "CMakeLists.txt", "VERSION", "LICENSE.en", "LICENSE.fr"
    no_copy_source = True

    # -------------------------
    # OPTIONS
    # -------------------------
    options = {
        "with_eigen": [True, False],
        "tracy": [True, False],
        "asan": [True, False],
        "ubsan": [True, False],
        "coverage": [True, False],
        "perf": [True, False],
    }

    default_options = {
        "with_eigen": False,
        "tracy": False,
        "asan": False,
        "ubsan": False,
        "coverage": False,
        "perf": False,
    }

    def set_version(self):
        with open("VERSION") as f:
            self.version = f.read().strip()

    def requirements(self):
        if self.options.with_eigen:
            self.requires("eigen/[^3.4.0]", transitive_headers=True)

    def build_requirements(self):
        self.test_requires("catch2/3.4.0")
        if self.options.tracy:
            # Profiling is a test-only dependency, never part of the public interface.
            self.test_requires("tracy/0.15.0")

    def validate(self):
        check_min_cppstd(self, 14)

    def layout(self):
        cmake_layout(self)

    def generate(self):
        tc = CMakeToolchain(self)

        tc.variables["ENABLE_TRACY"] = self.options.tracy
        tc.variables["ENABLE_ASAN"] = self.options.asan
        tc.variables["ENABLE_UBSAN"] = self.options.ubsan
        tc.variables["ENABLE_COVERAGE"] = self.options.coverage
        tc.variables["ENABLE_PERF"] = self.options.perf

        tc.variables["INTERPOLATION_WITH_EIGEN"] = bool(self.options.with_eigen)
        tc.generate()
        CMakeDeps(self).generate()

    def build(self):
        if self.conf.get("tools.build:skip_test", default=False):
            return

        cmake = CMake(self)
        cmake.configure()
        cmake.build()

        if not self.options.perf:
            # Sanitizer failures must propagate to Conan and CI.
            cmake.ctest(cli_args=["--output-on-failure"])

    def package(self):
        copy(self, "*", src=Path(self.source_folder) / "include",
             dst=Path(self.package_folder) / "include")

        # Generate the version header from VERSION (never checked in), using
        # the same template as CMake.
        version = (Path(self.source_folder) / "VERSION").read_text().strip()
        template = (Path(self.source_folder) / "cmake" / "version.hpp.in").read_text()
        version_header = Path(self.package_folder) / "include" / "interpolation" / "version.hpp"
        version_header.parent.mkdir(parents=True, exist_ok=True)
        version_header.write_text(template.replace("@INTERPOLATION_VERSION@", version))

        copy(self, "LICENSE.*", src=self.source_folder,
             dst=Path(self.package_folder) / "licenses")

    def package_info(self):
        self.cpp_info.set_property("cmake_file_name", "interpolation")
        self.cpp_info.set_property("cmake_target_name", "interpolation::interpolation")
        if self.options.with_eigen:
            self.cpp_info.defines.append("INTERPOLATION_WITH_EIGEN=1")
        self.cpp_info.bindirs = []
        self.cpp_info.libdirs = []

    def package_id(self):
        self.info.settings.clear()
        for option in ("tracy", "asan", "ubsan", "coverage", "perf"):
            self.info.options.rm_safe(option)