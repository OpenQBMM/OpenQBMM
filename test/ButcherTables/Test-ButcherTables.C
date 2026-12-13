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
    Test-ButcherTables

Description
    Checks every Runge-Kutta table of the ButcherTable library against the
    order conditions up to the order the scheme has.

    The integrator of explicitRhoFoam takes the coefficients in the form of
    Shu and Osher (1988), with \f$ U^{(0)} = U^n \f$:

    \f[
        U^{(i+1)} = \sum_{j \le i} c_{ij} U^{(j)}
          + \Delta t \sum_{j \le i} f_{ij} L(U^{(j)}),
        \qquad U^{n+1} = U^{(s)}
    \f]

    Where each row of c sums to one, every stage is
    \f$ U^{(i)} = U^n + \Delta t \sum_k a_{ik} L(U^{(k)}) \f$, with

    \f[
        a_{i+1,k} = \sum_{j \le i} c_{ij} a_{jk} + f_{ik},
        \qquad b_k = a_{sk}
    \f]

    which is the Butcher form of the scheme. A scheme is of order p when
    \f$ \sum_i b_i \Phi_i(t) = 1/\gamma(t) \f$ for every rooted tree t of
    up to p vertices, with \f$ \Phi(\bullet) = 1 \f$,
    \f$ \Phi_i([t_1 \ldots t_m]) = \prod_k \sum_j a_{ij} \Phi_j(t_k) \f$,
    \f$ \gamma(\bullet) = 1 \f$ and
    \f$ \gamma([t_1 \ldots t_m]) = |t| \prod_k \gamma(t_k) \f$ (Butcher,
    2016). The trees are generated here: 1, 1, 2, 4, 9 and 20 of orders one
    to six.

    For every table registered: the rows of c and f of lengths one to the
    number of stages, the rows of c summing to one, and every condition up
    to the order of the scheme to round-off. A table registered without an
    order here fails. The order reached is reported.

    Reference
    \verbatim
        "Numerical methods for ordinary differential equations"
        J C Butcher
        John Wiley & Sons, Third edition, 2016
    \endverbatim

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "hexCellFvMesh.H"
#include "ButcherTable.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;

void check(const string& name, const scalar error, const scalar tolerance)
{
    nChecks++;

    if (error <= tolerance)
    {
        Info<< "    passed: " << name.c_str() << " (" << error << ")" << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name.c_str() << " (" << error
            << ", tolerance " << tolerance << ")" << nl;
    }
}


//- Rooted trees up to a number of vertices: the children of each tree by
//  the index of the tree, in non-decreasing order, and its number of
//  vertices. Index 0 is the tree of one vertex.
class rootedTrees
{
    DynamicList<labelList> children_;

    DynamicList<label> order_;

    //- Append every tree of order n, its children a non-decreasing
    //  sequence of indices from first whose orders sum to remaining
    void build
    (
        const label n,
        const label remaining,
        const label first,
        const label nOld,
        DynamicList<label>& current
    )
    {
        if (remaining == 0)
        {
            children_.append(current);
            order_.append(n);
            return;
        }

        for (label t = first; t < nOld; t++)
        {
            if (order_[t] <= remaining)
            {
                current.append(t);
                build(n, remaining - order_[t], t, nOld, current);
                current.remove();
            }
        }
    }


public:

    rootedTrees(const label maxOrder)
    {
        children_.append(labelList());
        order_.append(1);

        for (label n = 2; n <= maxOrder; n++)
        {
            DynamicList<label> current;
            build(n, n - 1, 0, children_.size(), current);
        }
    }

    label size() const
    {
        return children_.size();
    }

    const labelList& children(const label t) const
    {
        return children_[t];
    }

    label order(const label t) const
    {
        return order_[t];
    }
};


//- Butcher matrix a and weights b of a table in the form of Shu and Osher
void butcherForm
(
    const List<scalarList>& c,
    const List<scalarList>& f,
    List<scalarList>& a,
    scalarList& b
)
{
    const label s = c.size();

    // Coefficients of U^(0) to U^(s) in the derivatives of the stages
    List<scalarList> stage(s + 1, scalarList(s, Zero));

    for (label i = 0; i < s; i++)
    {
        for (label j = 0; j <= i; j++)
        {
            for (label k = 0; k < s; k++)
            {
                stage[i + 1][k] += c[i][j]*stage[j][k];
            }

            stage[i + 1][j] += f[i][j];
        }
    }

    a = SubList<scalarList>(stage, s);
    b = stage[s];
}


//- Checks one table; returns the order its coefficients reach
label checkTable
(
    const word& name,
    const ButcherTable& table,
    const label order,
    const rootedTrees& trees
)
{
    const scalar tolerance = 1e-13;

    const List<scalarList> c(table.conservedVariablesCoeffs());
    const List<scalarList> f(table.fluxCoeffs());
    const label s = table.nSteps();

    bool shaped = (c.size() == s && f.size() == s);

    for (label i = 0; shaped && i < s; i++)
    {
        shaped = (c[i].size() == i + 1 && f[i].size() == i + 1);
    }

    check(name + ", rows of lengths 1 to nSteps", shaped ? 0 : 1, 0);

    if (!shaped)
    {
        return 0;
    }

    scalar rowSumError = 0;

    forAll(c, i)
    {
        rowSumError = max(rowSumError, mag(sum(c[i]) - 1));
    }

    check(name + ", rows of c sum to one", rowSumError, tolerance);

    List<scalarList> a;
    scalarList b;
    butcherForm(c, f, a, b);

    // Phi of every tree, then the largest error of the conditions of each
    // order
    List<scalarList> Phi(trees.size());
    scalarList gamma(trees.size());

    scalarList error(trees.order(trees.size() - 1) + 1, Zero);
    labelList nConditions(error.size(), Zero);

    for (label t = 0; t < trees.size(); t++)
    {
        Phi[t] = scalarList(s, scalar(1));
        gamma[t] = trees.order(t);

        for (const label child : trees.children(t))
        {
            gamma[t] *= gamma[child];

            for (label i = 0; i < s; i++)
            {
                scalar aPhi = 0;

                for (label j = 0; j < s; j++)
                {
                    aPhi += a[i][j]*Phi[child][j];
                }

                Phi[t][i] *= aPhi;
            }
        }

        scalar bPhi = 0;

        for (label i = 0; i < s; i++)
        {
            bPhi += b[i]*Phi[t][i];
        }

        const label p = trees.order(t);

        error[p] = max(error[p], mag(bPhi - 1/gamma[t]));
        nConditions[p]++;
    }

    label reached = 0;

    for (label p = 1; p < error.size() && error[p] <= tolerance; p++)
    {
        reached = p;
    }

    for (label p = 1; p <= order; p++)
    {
        check
        (
            name + ", the " + Foam::name(nConditions[p])
          + " conditions of order " + Foam::name(p),
            error[p],
            tolerance
        );
    }

    Info<< "    " << name << ": order = " << reached << ", stated = "
        << order << nl;

    return reached;
}


int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"

    Foam::simplifiedMeshes::hexCellFvMesh mesh(runTime);

    // The order of each scheme of the library
    HashTable<label> orders;
    orders.insert("Euler", 1);
    orders.insert("RK2", 2);
    orders.insert("RK2SSP", 2);
    orders.insert("RK3SSP", 3);
    orders.insert("RK4SSP", 4);
    orders.insert("RK45", 4);
    orders.insert("RKF45", 5);

    // One order beyond the highest, to report the order reached
    const rootedTrees trees(6);

    const wordList names
    (
        ButcherTable::dictionaryConstructorTablePtr_->sortedToc()
    );

    Info<< "Tables registered: " << names << nl;

    for (const word& name : names)
    {
        Info<< nl << name << nl;

        check
        (
            name + ", has an order stated",
            orders.found(name) ? 0 : 1,
            0
        );

        if (!orders.found(name))
        {
            continue;
        }

        autoPtr<ButcherTable> table
        (
            ButcherTable::dictionaryConstructorTable(name)(mesh)
        );

        checkTable(name, table(), orders[name], trees);
    }

    Info<< nl << "Tables of a stated order" << nl;

    for (const word& name : orders.sortedToc())
    {
        check
        (
            name + ", registered",
            names.found(name) ? 0 : 1,
            0
        );
    }

    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nChecks << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nChecks << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
