from fp_interface_tools import *
from collections import OrderedDict

DEF_BASE_CLASS_NAME = "Spurr_Type_Structure"

# Same name for VLIDORT and LIDORT
H_INTERFACE_ABSTRACT_BASENAME = "spurr_interface_types.h"

PARS_BASE_CLASS_VARS = [
    "lidort_success",
    "max_atmoswfs",
    "max_brdf_kernels",
    "max_brdf_parameters",
    "max_geometries",
    "max_messages",
    "max_partlayers",
    "max_sleavewfs",
    "max_surfacewfs",
    "max_user_levels",
    "max_user_obsgeoms",
    "max_user_relazms",
    "max_user_streams",
    "maxbeams",
    "maxfinelayers",
    "maxlayers",
    "maxmoments_input",
    "maxstreams",
    "maxstreams_brdf",
    "maxtotal",
    "smallnum",
    "upidx",
]

def parse_spurr_master_modules(source_base_path, module_file_list, ignore_routines=[], constructor_arguments={}, non_attribute_types={}):
    """Parse Spurr multiple scattering RT master modulies. 
    In master_file_list supply a list of filenames.
    For each entry in the list, specify a tuple to supply the filename and module name
    otherwise for a plain string entry the module name is expected to be the filename followed by _m"""

    # Preserve order for easier diffing against earlier versions of generation
    master_file_modules = OrderedDict() 

    for entry in module_file_list:
        if isinstance(entry, str):
            filename = entry
            module_name = os.path.splitext(os.path.basename(filename))[0] + '_m'
        elif hasattr(entry, "__iter__"):
            filename, module_name = entry
        else:
            raise Exception(f"Unknown master_file_list entry type: type(entry)")

        master_file_modules[os.path.join(source_base_path, filename)] = module_name

    # Parse master files
    def variable_configuration(routine_obj, var_obj):
        constructor_arg = False
        class_attribute = False

        if var_obj.name in constructor_arguments.get(routine_obj.parent.name, []):
            constructor_arg = True
            class_attribute = True
        elif type(var_obj.typedecl) is ftypes.Type and not var_obj.name in non_attribute_types.get(routine_obj.parent.name, []):
            class_attribute = True

        var_conf = { "constructor_arg": constructor_arg,
                     "class_attribute": class_attribute,
                     "store_bool_as_int": True,
                   }

        if type(var_obj.typedecl) is ftypes.Type:
            var_conf["accessor_return_const"] = False
            var_conf["accessor_method_const"] = False 

        return var_conf

    masters_list = parse_master_files(master_file_modules,
                                      variable_configuration=variable_configuration,
                                      ignore_routines=ignore_routines)

    return masters_list
