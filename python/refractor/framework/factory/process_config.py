from . import creator
from . import param

def process_config(config_def):

    if not isinstance(config_def, dict):
        raise TypeError("Configuration definition is expected to be a dict instance")

    if "creator" in config_def:
        creator_class = config_def["creator"]
    else:
        creator_class = creator.base.SaveToCommon

    # A creator leaves the registry of observers when it is called. One that is
    # never called, or that raises, would stay there and receive the objects of
    # the next configuration
    registry = creator.base.subscribed_observers
    before = { obj_type: list(observers) for obj_type, observers in registry.items() }

    try:
        return creator_class(config_def)()
    finally:
        for obj_type in list(registry):
            registry[obj_type] = [ obs for obs in registry[obj_type] if obs in before.get(obj_type, []) ]
            if len(registry[obj_type]) == 0:
                del registry[obj_type]


__all__ = ["process_config"]
