// The mass the crystals take from a species in a step is exact with the Euler
// scheme, which the transport of the moments requires itself, and one time step
// for the whole domain
if (LTS)
{
    FatalErrorInFunction
        << "The exchange of the crystals and the solution needs one time step "
        << "for the whole domain: local time stepping is not supported."
        << exit(FatalError);
}

{
    DynamicList<word> fieldNames;

    forAll(species, i)
    {
        fieldNames.append(species[i].name());
    }

    // The flux relative to a moving mesh is that of the scheme of the velocity
    if (mesh.dynamic())
    {
        fieldNames.append(U.name());
    }

    for (const word& name : fieldNames)
    {
        const word scheme(mesh.ddtScheme("ddt(" + name + ')'));

        if (scheme != "Euler")
        {
            FatalErrorInFunction
                << "The scheme ddt(" << name << ") is " << scheme
                << ": the exchange of the crystals and the solution needs "
                << "Euler."
                << exit(FatalError);
        }
    }
}
