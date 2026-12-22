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

if (mesh.dynamic() && !solveFlow)
{
    FatalErrorInFunction
        << "The mesh moves with the solution of the flow, and solveFlow is off."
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

    // A bounded scheme takes the divergence of the flux, times the field, off
    // the transport of the species
    forAll(species, i)
    {
        const word divName("div(" + phi.name() + ',' + species[i].name() + ')');
        ITstream& divScheme = mesh.divScheme(divName);

        if (divScheme.size() && divScheme[0].isWord("bounded"))
        {
            FatalErrorInFunction
                << "The scheme " << divName << " is bounded, which does not "
                << "conserve the species."
                << exit(FatalError);
        }
    }
}
