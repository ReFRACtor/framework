#include "atmosphere_fixture.h"
#include "deep_copy.h"
using namespace FullPhysics;
using namespace blitz;

AtmosphereFixture::AtmosphereFixture()
{
  atm = detached_copy(boost::dynamic_pointer_cast<AtmosphereStandard>
                      (config_atmosphere), config_state_vector);

  // Create a new SV for our copied Atmosphere to use
  statev.reset(new StateVector());

  attach_atmosphere_to_sv(atm, statev);
}

void AtmosphereFixture::attach_atmosphere_to_sv(boost::shared_ptr<AtmosphereStandard>& atmosphere, boost::shared_ptr<StateVector>& state_vector)
{
  // Attach state vector to atmosphere
  state_vector->add_observer(*atmosphere);

  // Need to reattach the copied atmosphere components to the SV one by one as done in the Lua config and in the same order
  atmosphere->attach_children_to_sv(*state_vector);

  // Push values initial values into the state vector
  state_vector->update_state(config_initial_guess->initial_guess());
}
