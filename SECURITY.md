# Security Policy

## Supported Versions

| Version | Supported |
|---------|-----------|
| 2.1.x   | Yes       |
| 2.0.x   | No: 2.1.1 has all of it, and the repair of a heap overflow that 2.0.0 to 2.1.0 have |
| 1.x (Rust) | No: 1.1.0 is its final release |

## Reporting a Vulnerability

If you discover a security vulnerability in falak, please report it
responsibly through **GitHub Security Advisories**:

1. Go to the [Security tab](https://github.com/MacCracken/falak/security/advisories) of this repository.
2. Click **"Report a vulnerability"**.
3. Fill in the details and submit.

**Do not open a public issue for security vulnerabilities.**

## Response Timeline

| Action | Target |
|---|---|
| Acknowledgement | Within **48 hours** |
| Initial assessment | Within **5 business days** |
| Fix for critical severity | Within **14 days** |
| Fix for high severity | Within **30 days** |
| Fix for moderate/low severity | Next scheduled release |

## Scope

This policy covers the `falak` crate and its published API. Vulnerabilities
in dependencies should be reported to the respective upstream projects (and
flagged here if they affect falak users).

## Disclosure

We follow coordinated disclosure. Once a fix is released, we will publish a
security advisory crediting the reporter (unless anonymity is requested).
