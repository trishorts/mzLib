using System;
using System.Linq;
using System.Text.RegularExpressions;

namespace UsefulProteomicsDatabases
{
    /// <summary>
    /// The access PRIDE gives a referee to one project that is not public yet: its accession and a reviewer token.
    /// </summary>
    /// <remarks>
    /// A class and not a record, and with nothing public that reads a value back, as <see cref="PrideDepositLogin"/> is: the
    /// token then cannot reach a log, an exception message or a serialized settings file by accident. mzLib never stores it
    /// and looks for it nowhere; where it is kept is the caller's decision.
    /// </remarks>
    public sealed class PrideReviewerLogin
    {
        private static readonly Regex AccessionShape = new(@"\A[A-Z]{2,4}[0-9]{4,}\z", RegexOptions.CultureInvariant);

        /// <summary>The login, as PRIDE gives it to a referee.</summary>
        /// <param name="accession">The project's accession, e.g. "PXD012345".</param>
        /// <param name="token">The project's reviewer token.</param>
        /// <exception cref="ArgumentException">The accession does not have the form of one, or the token is blank or holds a control character. The message never repeats the value.</exception>
        public PrideReviewerLogin(string accession, string token)
        {
            Accession = accession?.Trim().ToUpperInvariant() ?? string.Empty;
            // Not repeated: when the two values are swapped, this one is the token.
            if (!AccessionShape.IsMatch(Accession))
                throw new ArgumentException("The accession does not have the form of a PRIDE accession, such as 'PXD012345'.", nameof(accession));

            Token = token?.Trim() ?? string.Empty;
            if (Token.Length == 0)
                throw new ArgumentException("The reviewer token is empty.", nameof(token));
            if (Token.Any(char.IsControl))
                throw new ArgumentException("The reviewer token holds a line break or another control character: copy it again.", nameof(token));
        }

        internal string Accession { get; }
        internal string Token { get; }

        /// <summary>Says what this is, and none of its values.</summary>
        public override string ToString() => "a PRIDE reviewer login";
    }
}
