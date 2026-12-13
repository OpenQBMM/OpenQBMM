/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    Test-MappedPtrList

Description
    Tests the mappedPtrList class: construction from a size and the orders,
    set() with a pointer and with an autoPtr, access by orders through the
    variadic and the labelList overloads of operator(), found(), setMap()
    with new orders and with those of another list, and setSize(). Scalars
    are written exactly and compared within SMALL, so any difference is a
    wrong element.

\*---------------------------------------------------------------------------*/

#include "IOstreams.H"
#include "mappedPtrList.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void checkScalar
(
    const word& description,
    const scalar computed,
    const scalar expected
)
{
    if (mag(computed - expected) > SMALL)
    {
        FatalErrorInFunction
            << description << " does not match: " << endl
            << "  Expected value: " << expected << endl
            << "  Computed value: " << computed << endl
            << exit(FatalError);
    }
}

void checkBool
(
    const word& description,
    const bool computed,
    const bool expected
)
{
    if (computed != expected)
    {
        FatalErrorInFunction
            << description << " does not match: " << endl
            << "  Expected value: " << expected << endl
            << "  Computed value: " << computed << endl
            << exit(FatalError);
    }
}


// Construction from a size and the orders, elements set by pointer, and
// access through the variadic and labelList overloads of operator(), const
// and not: each returns the value set at its orders.
void testConstructAndAccess()
{
    Info<< "Testing construction and access" << endl;

    labelListList orders(6);
    orders[0] = labelList({0, 0});
    orders[1] = labelList({1, 0});
    orders[2] = labelList({0, 1});
    orders[3] = labelList({1, 1});
    orders[4] = labelList({2, 0});
    orders[5] = labelList({0, 2});

    mappedPtrList<scalar> mp(6, orders);

    forAll(orders, oi)
    {
        mp.set(orders[oi], new scalar(oi + 1));
    }

    checkScalar("mp(0,0)", mp(0, 0), 1.0);
    checkScalar("mp(1,0)", mp(1, 0), 2.0);
    checkScalar("mp(0,1)", mp(0, 1), 3.0);
    checkScalar("mp(1,1)", mp(1, 1), 4.0);
    checkScalar("mp(2,0)", mp(2, 0), 5.0);
    checkScalar("mp(0,2)", mp(0, 2), 6.0);

    const mappedPtrList<scalar>& cmp = mp;
    checkScalar("cmp(1,0)", cmp(1, 0), 2.0);

    checkScalar
    (
        "mp(labelList{2,0}) vs mp(2,0)",
        mp(labelList({2, 0})),
        mp(2, 0)
    );

    checkBool("set(0)", mp.set(label(0)), true);
    checkBool("set({0,0})", mp.set(orders[0]), true);

    Info<< "OK" << endl;
}


// The autoPtr overload of set(): the element is set and holds the value.
void testSetAutoPtr()
{
    Info<< "Testing set() with autoPtr" << endl;

    labelListList orders(2);
    orders[0] = labelList({0});
    orders[1] = labelList({1});

    mappedPtrList<scalar> mp(2, orders);

    autoPtr<scalar> value(new scalar(42.0));
    mp.set(orders[1], std::move(value));

    checkBool("set(1) after autoPtr set", mp.set(label(1)), true);
    checkScalar("mp(1) after autoPtr set", mp(1), 42.0);

    Info<< "OK" << endl;
}


// found() is true for the orders declared, false for orders not declared,
// and false for orders of more components than the list has dimensions.
void testFound()
{
    Info<< "Testing found()" << endl;

    labelListList orders(3);
    orders[0] = labelList({0, 0});
    orders[1] = labelList({1, 0});
    orders[2] = labelList({0, 1});

    mappedPtrList<scalar> mp(3, orders);

    checkBool("found(0,0)", mp.found(0, 0), true);
    checkBool("found(1,0)", mp.found(1, 0), true);
    checkBool("found(1,1)", mp.found(1, 1), false);
    checkBool("found({0,0,0})", mp.found(labelList({0, 0, 0})), false);

    Info<< "OK" << endl;
}


// setMap(const labelListList&) keys an existing list with orders of
// another number of dimensions: found() sees the new orders, not the old.
void testSetMapFromIndexes()
{
    Info<< "Testing setMap(const labelListList&)" << endl;

    labelListList orders(3);
    orders[0] = labelList({0});
    orders[1] = labelList({1});
    orders[2] = labelList({2});

    mappedPtrList<scalar> mp(3, orders);

    labelListList newOrders(3);
    newOrders[0] = labelList({0, 0});
    newOrders[1] = labelList({1, 0});
    newOrders[2] = labelList({0, 1});

    mp.setMap(newOrders);

    checkBool("found(0,0) after setMap(indexes)", mp.found(0, 0), true);
    checkBool("found(1,0) after setMap(indexes)", mp.found(1, 0), true);
    checkBool("found(0,1) after setMap(indexes)", mp.found(0, 1), true);
    checkBool("found(2,2) after setMap(indexes)", mp.found(2, 2), false);

    Info<< "OK" << endl;
}


// setMap() with the orders of another list, as a list that shares the
// nodes of a quadrature is keyed with its node indexes. Keyed again with
// orders of fewer dimensions, the list does not keep the dimensions of the
// first orders.
void testSetMapFromAnotherList()
{
    Info<< "Testing setMap with the orders of another list" << endl;

    labelListList orders2D(3);
    orders2D[0] = labelList({0, 0});
    orders2D[1] = labelList({1, 0});
    orders2D[2] = labelList({0, 1});

    mappedPtrList<scalar> source2D(3, orders2D);

    mappedPtrList<scalar> mp(3, orders2D);
    mp.setMap(source2D.indexes());

    checkBool("found(1,0) after setMap(2-D orders)", mp.found(1, 0), true);
    checkBool("found(0,1) after setMap(2-D orders)", mp.found(0, 1), true);

    labelListList orders1D(3);
    orders1D[0] = labelList({0});
    orders1D[1] = labelList({1});
    orders1D[2] = labelList({2});

    mappedPtrList<scalar> source1D(3, orders1D);
    mp.setMap(source1D.indexes());

    checkBool
    (
        "found({2}) after re-setMap to 1-D orders",
        mp.found(labelList({2})),
        true
    );

    checkBool
    (
        "found(0,1) after re-setMap to 1-D orders",
        mp.found(0, 1),
        false
    );

    Info<< "OK" << endl;
}


// setSize() keeps the elements at the positions the old and the new list
// share, and the new element is set at its orders.
void testSetSizeResize()
{
    Info<< "Testing setSize()/resize()" << endl;

    labelListList orders(2);
    orders[0] = labelList({0});
    orders[1] = labelList({1});

    mappedPtrList<scalar> mp(2, orders);
    mp.set(orders[0], new scalar(100.0));
    mp.set(orders[1], new scalar(200.0));

    labelListList newOrders(3);
    newOrders[0] = labelList({0});
    newOrders[1] = labelList({1});
    newOrders[2] = labelList({2});

    mp.setSize(3, newOrders);
    mp.set(newOrders[2], new scalar(300.0));

    checkScalar("mp(0) after setSize", mp(0), 100.0);
    checkScalar("mp(1) after setSize", mp(1), 200.0);
    checkScalar("mp(2) after setSize", mp(2), 300.0);

    Info<< "OK" << endl;
}


int main(int argc, char *argv[])
{
    Info<< "Testing mappedPtrList\n" << endl;

    testConstructAndAccess();
    testSetAutoPtr();
    testFound();
    testSetMapFromIndexes();
    testSetMapFromAnotherList();
    testSetSizeResize();

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
