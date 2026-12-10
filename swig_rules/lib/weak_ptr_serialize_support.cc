#include "weak_ptr_serialize_support.h"
#include <set>
#include <vector>

using namespace SWIG_MAPPER_NAMESPACE;

namespace {
// The mark sets of this thread, one per PtrSerializeScope, innermost
// last. The first one is used outside any scope and is never removed.
std::vector<std::set<const GenericObject*>>& mark_stack()
{
  thread_local std::vector<std::set<const GenericObject*>> s(1);
  return s;
}

std::set<const GenericObject*>& marks()
{
  return mark_stack().back();
}
} // namespace

void SWIG_MAPPER_NAMESPACE::clear_ptr_serialized_reference()
{
  marks().clear();
}

void SWIG_MAPPER_NAMESPACE::add_ptr_serialized_reference(const GenericObject* P)
{
  marks().insert(P);
}

bool SWIG_MAPPER_NAMESPACE::is_ptr_serialized(const GenericObject* P)
{
  return marks().count(P) > 0;
}

SWIG_MAPPER_NAMESPACE::PtrSerializeScope::PtrSerializeScope()
{
  mark_stack().emplace_back();
}

SWIG_MAPPER_NAMESPACE::PtrSerializeScope::~PtrSerializeScope()
{
  mark_stack().pop_back();
}
