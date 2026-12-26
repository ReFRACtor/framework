import os
import re
from collections import OrderedDict

from fparser.one import typedecl_statements as ftypes
from fparser import api as fapi
from fparser.one import block_statements as block

from fp_interface_tools import parse_master_files
from variable_wrappers import get_class_name, TypeWrapper
from class_wrappers import TypeClass

def parse_pars_wrapper(source_base_path, filename, module_name, ignore_variables=[], use_source_only_files=[]):
    def use_pars_var(var_name):
        # Do include certain pars variabls
        if not type(var_name) is str:
            return False
        elif re.match("fmt_", var_name):
            return False
        else:
            return True

    pars_filename = os.path.join(source_base_path, filename)
    source_only_list = [ os.path.join(source_base_path, fn) for fn in use_source_only_files ]

    pars_tree = fapi.parse(pars_filename,
                           isfree=True, isstrict=False,
                           source_only=source_only_list)

    pars_module = pars_tree.a.module[module_name]
    pars_var_names = filter(use_pars_var, pars_module.a.variable_names)
    pars_wrapper = TypeClass(pars_module, 
                             variable_names=pars_var_names, 
                             c_store_var_name="{name}",
                             no_deref_accessor=True,
                             char_in_type=False,
                             ignore_variables=ignore_variables)

    return pars_wrapper

def parse_spurr_type_wrappers(source_base_path, def_filenames, ignore_modules={}, use_source_only_files=[], rename_varable_accessor={}):

    source_only_list = [ os.path.join(source_base_path, fn) for fn in use_source_only_files ]

    # Parse definition files
    def_type_vars = []
    for base_fn in def_filenames:
        def_fn = os.path.join(source_base_path, base_fn)

        def_tree = fapi.parse(def_fn, isfree=True, isstrict=False,
                              source_only=source_only_list)

        for mod_name, mod_obj in def_tree.a.module.items():
            # Ignore some modules coming from use statements
            if mod_name not in ignore_modules:
                # Pull in the types from each module
                # Scan through content manually because .a.type_decls
                # does not preserve order and order is important 
                # when types are used within other types
                for content_obj in mod_obj.content:
                    # Cannot link to private types
                    if isinstance(content_obj, block.Type) and content_obj.is_public():
                        def_type_vars.append(content_obj)

    # Find source object names for routine to copy from BRDF objects
    # into *LIDORT objects
    sup_copy_source_objs = {}
    for def_type_obj in def_type_vars:
        match = re.search('brdf_(.*sup)_outputs', def_type_obj.name)
        if match:
            sup_copy_source_objs[match.group(1)] = get_class_name(def_type_obj.name)

    # Specialized routines for copying supplement BRDF values into
    # the *LIDORT BRDF types
    def sup_brdf_copy_routines(type_obj):
        
        if type_obj.name.find("linsup") >= 0:
            source_obj = sup_copy_source_objs["linsup"]
        else:
            source_obj = sup_copy_source_objs["sup"]

        copy_routine = """

void copy_from_sup({source_obj}& supp_obj) {{ 
  // This is only safe for if the BRDF and LIDORT
  // sup structures are the exact same structure, but with different
  // names. This MUST be reevaluated on for each version upgrade
  void* sup_ptr = supp_obj.fortran_type_ptr();
  {name}_c_copy(&sup_ptr, &fortran_type_c);
}}
    """.format(source_obj=source_obj, name=type_obj.name)

        sup_config = {}
        sup_config['addl_c_public_methods'] = copy_routine

        return sup_config 

    def_type_wrappers = []
    for def_type_obj in def_type_vars:
        addl_config = {}
        if re.search('lidort_.*sup_brdf', def_type_obj.name):
            addl_config.update( sup_brdf_copy_routines(def_type_obj) )
        def_type_wrappers.append( TypeClass(def_type_obj, rename_varable_accessor=rename_varable_accessor, **addl_config) )

    return def_type_wrappers 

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

def define_abstract_pars(pars_wrappers):

    common_vars = OrderedDict()
    for wrapper in pars_wrappers:
        for var in wrapper.variables:
            common_vars[var.name] = common_vars.get(var.name, [])
            common_vars[var.name].append(var)

    abstract_variables = []
    concrete_variables = []
    for var_name, var_list in common_vars.items():
        if len(var_list) == 2:
            var_a, var_b = var_list

            if var_a.c_get_accessor_sig() == var_b.c_get_accessor_sig():
                abstract_variables.append(var_a)
            else:
                concrete_variables.append(var_name)

    abstract_pars_def = {
        'abstract_name': pars_wrappers[0].abstract_name,
        'variables': abstract_variables,
        'output_operator': pars_wrappers[0].c_output_operator(use_accessor=True, as_printable=True, abstract=True) 
    }

    return abstract_pars_def

def _match_wrapper_classes(inp_wrappers):
    """Find wrapper class that match with the same derived abstract name"""

    wrapper_abstract_mapping = OrderedDict()

    for wrapper_class in inp_wrappers:
        abstract_list = \
            wrapper_abstract_mapping[wrapper_class.abstract_name] = wrapper_abstract_mapping.get(wrapper_class.abstract_name, [])
        abstract_list.append(wrapper_class)

    # Examine gathered classes, keep only those where there are exactly 2 mapped to the same abstract name
    matched_wrappers = OrderedDict()
    for abstract_name, wrapper_list in wrapper_abstract_mapping.items():

        # Remove abstract types that do not exist in both codes
        if len(wrapper_list) != 2:
            removed_classes = [t.class_name for t in wrapper_list]
            print(f"Removing non-common abstract class name {abstract_name} with implementations {removed_classes}")
        else:
            matched_wrappers[abstract_name] = wrapper_list

    return matched_wrappers

def _match_variables(inp_variables):
    """Find common variables with the same accessor name"""

    matched_vars = OrderedDict()

    for var in inp_variables:
        if isinstance(var, TypeWrapper):
            match_name = var.abstract_accessor_name()
        else:
            match_name = var.accessor_name

        matched_vars[match_name] = matched_vars.get(match_name, [])
        matched_vars[match_name].append(var)

    common_vars = []
    rejected_vars = [] 
    for var_name, var_list in matched_vars.items():
        if len(var_list) == 2:
            var_1, var_2 = var_list

            if (var_1.c_get_accessor_sig() == var_2.c_get_accessor_sig()) or (isinstance(var_1, TypeWrapper) and isinstance(var_2, TypeWrapper)):
                # Names and signatures match, doesn't matter which to add
                common_vars.append(var_1)
            else:
                rejected_vars.append(var_name)

    return common_vars, rejected_vars

def _match_routines(inp_routines):
    """Find common routines with the same signature"""

    matched_routines = OrderedDict()

    for routine in inp_routines:
        # Match on the C routine name put into .h files
        match_name = routine.c_routine_name_func(routine.module_name, routine.name)

        # Ignore BRDF _init routines
        if match_name.find("_init") < 0:
            matched_routines[match_name] = matched_routines.get(match_name, [])
            matched_routines[match_name].append(routine)

    common_routines = []
    rejected_routines = [] 
    for routine_name, routine_list in matched_routines.items():
        if len(routine_list) == 2:
            routine_1, routine_2 = routine_list

            wrapper_1 = routine_1.c_wrapper()
            wrapper_2 = routine_2.c_wrapper()

            if wrapper_1['signature'] == wrapper_2['signature']:
                # Names and signatures match, doesn't matter which to add
                common_routines.append(routine_1)
            else:
                rejected_routines.append(routine_name)

    return common_routines, rejected_routines

def define_abstract_types(inp_type_wrappers):
    """Find common type classes based on their derived abstract name. Look for methods in the classes
    that have common signature. Return a set of definitions of abstract classes with their common 
    variables. 
    
    Supply with all type wrappers from two RTs, ie a list of all LIDORT and all VLIDORT type wrappers.
    
    The output is a list of dictionaries not a list of TypeClass objects"""

    # Find types that match with the same derived abstract name
    matched_types = _match_wrapper_classes(inp_type_wrappers)

    # Examine gathered types
    abstract_type_list = []
    for abstract_name, type_wrapper_list in matched_types.items():

        common_vars, rejected_vars = _match_variables(type_wrapper_list[0].variables + type_wrapper_list[1].variables)

        type_def = {
            'abstract_name': abstract_name,
            'abstract_variables': common_vars,
            'concrete_variables': rejected_vars,
            'output_operator': type_wrapper_list[0].c_output_operator(use_accessor=True, as_printable=True, abstract=True)
        }

        abstract_type_list.append(type_def)

    return abstract_type_list

def define_abstract_masters(inp_masters):
    """Find common masters modules based on their derived abstract name. Look for methods in the classes
    that have common signature. Return a set of definitions of abstract classes with their common 
    variables. 
    
    Supply with all master modules from two RTs, ie a list of all LIDORT and all VLIDORT modules.
    
    The output is a list of dictionaries not a list of MasterClass objects"""

    # Find types that match with the same derived abstract name
    matched_masters = _match_wrapper_classes(inp_masters)

    # Examine gathered types
    abstract_master_list = []
    for abstract_name, masters_list in matched_masters.items():

        common_attrs, rejected_attrs = _match_variables(masters_list[0].attributes + masters_list[1].attributes)
        common_routines, rejected_routines = _match_routines(masters_list[0].routines + masters_list[1].routines)

        master_def = {
            'abstract_name': abstract_name,
            'abstract_attributes': common_attrs,
            'concrete_attributes': rejected_attrs,
            'abstract_routines': common_routines,
            'concrete_routines': rejected_routines,
            'output_operator': masters_list[0].c_output_operator(use_accessor=True, as_printable=True, abstract=True)
        }

        abstract_master_list.append(master_def)

    return abstract_master_list
