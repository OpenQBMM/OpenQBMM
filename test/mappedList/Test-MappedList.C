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
    Test-MappedList

Description
    Tests the mappedList class: access to an element by its orders, through
    the variadic and the labelList overloads of operator(), const and not,
    against the value written at its position; found(); setSize() and
    resize(); indexes() and listToWord(). Orders with leading zeros, orders
    of ten or more and a list of thirteen dimensions with an order of 40
    check that two different orders never reach the same element. Scalars
    are compared within SMALL; they are written exactly, so any difference
    is a wrong element.

\*---------------------------------------------------------------------------*/

#include "IOstreams.H"
#include "mappedList.H"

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

void checkLabel
(
    const word& description,
    const label computed,
    const label expected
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


// Univariate access through the variadic and labelList overloads of
// operator(), const and not: each returns the value written, and the
// position of an element is the one its orders were given at.
void testUnivariateAccess()
{
    Info<< "Testing univariate access" << endl;

    labelListList orders(4);
    orders[0] = labelList({0});
    orders[1] = labelList({1});
    orders[2] = labelList({2});
    orders[3] = labelList({3});

    mappedList<scalar> ml(4, orders, 0.0);

    ml(0) = 10.0;
    ml(1) = 20.0;
    ml(orders[2]) = 30.0;
    ml(labelList({3})) = 40.0;

    const mappedList<scalar>& cml = ml;

    checkScalar("ml(0)", ml(0), 10.0);
    checkScalar("ml(1)", ml(1), 20.0);
    checkScalar("ml(2)", ml(2), 30.0);
    checkScalar("ml(3)", ml(3), 40.0);

    checkScalar("cml(0)", cml(0), 10.0);
    checkScalar("cml(3)", cml(3), 40.0);

    checkScalar("ml(orders[0])", ml(orders[0]), 10.0);
    checkScalar("cml(orders[3])", cml(orders[3]), 40.0);

    // Underlying List storage order matches the constructor's index order
    checkScalar("ml[0]", ml[0], 10.0);
    checkScalar("ml[3]", ml[3], 40.0);

    Info<< "OK" << endl;
}


// Bivariate access: every element is read back by the variadic overload
// with the value written by the labelList one, and the two overloads agree
// on (1 0).
void testMultivariateAccess()
{
    Info<< "Testing multivariate access" << endl;

    labelListList orders(6);
    orders[0] = labelList({0, 0});
    orders[1] = labelList({1, 0});
    orders[2] = labelList({0, 1});
    orders[3] = labelList({1, 1});
    orders[4] = labelList({2, 0});
    orders[5] = labelList({0, 2});

    mappedList<scalar> ml(6, orders, 0.0);

    forAll(orders, oi)
    {
        ml(orders[oi]) = scalar(oi + 1);
    }

    checkScalar("ml(0,0)", ml(0, 0), 1.0);
    checkScalar("ml(1,0)", ml(1, 0), 2.0);
    checkScalar("ml(0,1)", ml(0, 1), 3.0);
    checkScalar("ml(1,1)", ml(1, 1), 4.0);
    checkScalar("ml(2,0)", ml(2, 0), 5.0);
    checkScalar("ml(0,2)", ml(0, 2), 6.0);

    const mappedList<scalar>& cml = ml;

    checkScalar("cml(1,0)", cml(1, 0), 2.0);
    checkScalar("cml(0,1)", cml(0, 1), 3.0);

    checkScalar
    (
        "ml(labelList{1,0}) vs ml(1,0)",
        ml(labelList({1, 0})),
        ml(1, 0)
    );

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

    mappedList<scalar> ml(3, orders, 0.0);

    checkBool("found(0,0)", ml.found(0, 0), true);
    checkBool("found(1,0)", ml.found(1, 0), true);
    checkBool("found(0,1)", ml.found(0, 1), true);
    checkBool("found(1,1)", ml.found(1, 1), false);
    checkBool("found({1,0})", ml.found(labelList({1, 0})), true);
    checkBool("found({0,0,0})", ml.found(labelList({0, 0, 0})), false);

    Info<< "OK" << endl;
}


// setSize() and resize() rebuild the map on the new orders and keep the
// values at the positions the old and the new list share.
void testSetSizeResize()
{
    Info<< "Testing setSize()/resize()" << endl;

    labelListList orders(2);
    orders[0] = labelList({0});
    orders[1] = labelList({1});

    mappedList<scalar> ml(2, orders, 0.0);
    ml(0) = 100.0;
    ml(1) = 200.0;

    labelListList newOrders(3);
    newOrders[0] = labelList({0});
    newOrders[1] = labelList({1});
    newOrders[2] = labelList({2});

    ml.setSize(3, newOrders);
    ml(2) = 300.0;

    checkScalar("ml(0) after setSize", ml(0), 100.0);
    checkScalar("ml(1) after setSize", ml(1), 200.0);
    checkScalar("ml(2) after setSize", ml(2), 300.0);
    checkBool("found(2) after setSize", ml.found(2), true);
    checkBool("found(5) after setSize", ml.found(5), false);

    labelListList resizeOrders(4);
    resizeOrders[0] = labelList({0});
    resizeOrders[1] = labelList({1});
    resizeOrders[2] = labelList({2});
    resizeOrders[3] = labelList({3});

    ml.resize(4, resizeOrders);
    ml(3) = 400.0;

    checkScalar("ml(3) after resize", ml(3), 400.0);

    Info<< "OK" << endl;
}


// indexes() returns the orders as declared, nDimensions() their number of
// components, and listToWord() the word of an order list in field names.
void testIndexesAndStaticHelpers()
{
    Info<< "Testing indexes() and static helpers" << endl;

    labelListList orders(3);
    orders[0] = labelList({0, 0});
    orders[1] = labelList({1, 0});
    orders[2] = labelList({0, 1});

    mappedList<scalar> ml(3, orders, 0.0);

    checkLabel("indexes().size()", ml.indexes().size(), 3);
    checkLabel("nDimensions()", ml.nDimensions(), 2);
    checkBool("indexes()[2] == (0 1)", ml.indexes()[2] == orders[2], true);

    // The orders of several dimensions are joined by underscores, so that
    // (1 10) and (11 0) are named apart; a single order is written alone
    if (mappedList<scalar>::listToWord(labelList({1, 2, 3})) != "1_2_3")
    {
        FatalErrorInFunction
            << "listToWord({1, 2, 3}) does not match the expected word "
            << "\"1_2_3\"" << endl
            << exit(FatalError);
    }

    if
    (
        mappedList<scalar>::listToWord(labelList({1, 10}))
     == mappedList<scalar>::listToWord(labelList({11, 0}))
    )
    {
        FatalErrorInFunction
            << "listToWord gives (1 10) and (11 0) the same word" << endl
            << exit(FatalError);
    }

    if (mappedList<scalar>::listToWord(labelList({12})) != "12")
    {
        FatalErrorInFunction
            << "listToWord({12}) does not match the expected word \"12\""
            << endl
            << exit(FatalError);
    }

    Info<< "OK" << endl;
}


// Orders whose first component is zero in every element: each is read
// back with its own value in a list of three dimensions.
void testLeadingZeroOrders()
{
    Info<< "Testing orders with leading zeros" << endl;

    labelListList orders(4);
    orders[0] = labelList({0, 0, 0});
    orders[1] = labelList({0, 1, 0});
    orders[2] = labelList({0, 1, 1});
    orders[3] = labelList({0, 2, 0});

    mappedList<scalar> ml(4, orders, 0.0);

    forAll(orders, oi)
    {
        ml(orders[oi]) = scalar(oi + 1);
    }

    checkScalar("ml(0,0,0)", ml(0, 0, 0), 1.0);
    checkScalar("ml(0,1,0)", ml(0, 1, 0), 2.0);
    checkScalar("ml(0,1,1)", ml(0, 1, 1), 3.0);
    checkScalar("ml(0,2,0)", ml(0, 2, 0), 4.0);

    Info<< "OK" << endl;
}


// Orders of ten or more are distinct elements, found by their orders
// exactly: (1 10) and (11 0), (0 10) and (1 0), (255 300). Orders not
// declared, an order of 1024 beyond what the packed key holds, and a
// negative order are not found.
void testOrdersOfTenOrMore()
{
    Info<< "Testing orders of ten or more" << endl;

    labelListList orders(5);
    orders[0] = labelList({1, 10});
    orders[1] = labelList({11, 0});
    orders[2] = labelList({1, 0});
    orders[3] = labelList({0, 10});
    orders[4] = labelList({255, 300});

    mappedList<scalar> ml(5, orders, 0.0);

    forAll(orders, oi)
    {
        ml(orders[oi]) = scalar(oi + 1);
    }

    checkScalar("ml(1,10)", ml(1, 10), 1.0);
    checkScalar("ml(11,0)", ml(11, 0), 2.0);
    checkScalar("ml(1,0)", ml(1, 0), 3.0);
    checkScalar("ml(0,10)", ml(0, 10), 4.0);
    checkScalar("ml(255,300)", ml(255, 300), 5.0);
    checkBool("found(11)", ml.found(11), true);
    checkBool("found(10,1)", ml.found(10, 1), false);
    checkBool("found(0,1)", ml.found(0, 1), false);
    checkBool
    (
        "found(1024,0), an order past what the key holds",
        ml.found(1024, 0),
        false
    );
    checkBool("found(-1,0)", ml.found(-1, 0), false);

    Info<< "OK" << endl;
}


// A list of thirteen dimensions, as the moments of a mixture fraction and a
// dozen reacting scalars, with an order of 40 on the first: the orders do
// not fit into a key of 64 bits, and the list finds its elements by a hash
// of the orders checked against the orders themselves. Leading orders reach
// the element whose other orders are zero.
void testManyDimensions()
{
    Info<< "Testing a list of thirteen dimensions" << endl;

    const label nDims = 13;

    labelListList orders(nDims + 2);
    orders[0] = labelList(nDims, Zero);

    for (label dimi = 0; dimi < nDims; dimi++)
    {
        orders[dimi + 1] = labelList(nDims, Zero);
        orders[dimi + 1][dimi] = 1;
    }

    orders[nDims + 1] = labelList(nDims, Zero);
    orders[nDims + 1][0] = 40;

    mappedList<scalar> ml(nDims + 2, orders, 0.0);

    forAll(orders, oi)
    {
        ml(orders[oi]) = scalar(oi);
    }

    labelList last(nDims, Zero);
    last[nDims - 1] = 1;

    checkScalar("the last first-order moment", ml(last), scalar(nDims));
    checkScalar("the first one, by its leading order", ml(0, 1), 2.0);
    checkScalar("the zero-order moment, as ml(0)", ml(0), 0.0);

    labelList two(nDims, Zero);
    two[nDims - 1] = 2;

    checkBool("a second order that is not there", ml.found(two), false);
    checkScalar
    (
        "the order 40 of the first dimension",
        ml(40),
        scalar(nDims + 1)
    );
    checkBool("an order 41 that is not there", ml.found(41), false);

    Info<< "OK" << endl;
}


int main(int argc, char *argv[])
{
    Info<< "Testing mappedList\n" << endl;

    testUnivariateAccess();
    testMultivariateAccess();
    testFound();
    testSetSizeResize();
    testIndexesAndStaticHelpers();
    testLeadingZeroOrders();
    testOrdersOfTenOrMore();
    testManyDimensions();

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
