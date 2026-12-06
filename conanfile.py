from conan import ConanFile
class NBrainClinicalConan(ConanFile):
    name = "nbrain-clinical-cpp20"
    version = "1.0.0"
    license = "MIT"
    url = "https://github.com/NBrain-Studio/nbrain-clinical-cpp20"
    exports_sources = "include/*", "LICENSE"
    no_copy_source = True
