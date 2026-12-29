from .base import Creator
from .. import param

import refractor.framework as rf

class DefaultConstants(Creator):

    def create(self, **kwargs):
        return rf.DefaultConstant()


__all__ = ["DefaultConstants"]
